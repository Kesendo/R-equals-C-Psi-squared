#!/usr/bin/env python3
"""
The Mixed Bridge: a Hamiltonian Bond and Dissipative Jumps Together
===================================================================
Test 1: Map over (J_bridge, kappa) -- where the palindrome holds
Test 3: Bidirectionality in the mixed bridge
Test 4: Pi operator in the mixed system
Test 2: How the pairs part as kappa grows
Test 5: Can kappa be read?
Test 6: Jumps across the boundary that keep the palindrome

The palindrome pairs the eigenvalues of L about one point -Sg. If they pair,
their mean is that point, and their mean is trace(L)/dim. So there is one
centre to score at, Sg = -trace(L)/dim, and nothing to search for.

Script: simulations/mixed_bridge.py
Output: simulations/results/mixed_bridge.txt
"""

import numpy as np
from itertools import product as iprod
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
import os, sys, time

# ============================================================
# OUTPUT
# ============================================================
OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "results", "mixed_bridge.txt")
_outf = None  # opened by the first log(), so importing this module leaves the file alone
if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

def log(msg=""):
    global _outf
    if _outf is None:
        _outf = open(OUT_PATH, "w", encoding="utf-8", buffering=1)
    print(msg, flush=True)
    _outf.write(msg + "\n")
    _outf.flush()

# ============================================================
# INFRASTRUCTURE
# ============================================================
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, sx, sy, sz]

N = 4
d = 2 ** N   # 16
d2 = d * d   # 256


def site_op(op, k):
    ops = [I2] * N; ops[k] = op
    r = ops[0]
    for o in ops[1:]: r = np.kron(r, o)
    return r


def build_H_heisenberg(bonds, J=1.0):
    H = np.zeros((d, d), dtype=complex)
    for i, j in bonds:
        for P in [sx, sy, sz]:
            H += J * site_op(P, i) @ site_op(P, j)
    return H


def build_L_H(H):
    Id = np.eye(d)
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def build_L_D_zdeph(gammas):
    L_D = np.zeros((d2, d2), dtype=complex)
    for k in range(N):
        Zk = site_op(sz, k)
        L_D += gammas[k] * (np.kron(Zk, Zk.conj()) - np.eye(d2))
    return L_D


def add_lindblad_jump(L, F, kappa):
    Id = np.eye(d)
    FdF = F.conj().T @ F
    L += kappa * (np.kron(F, F.conj())
                  - 0.5 * np.kron(FdF, Id)
                  - 0.5 * np.kron(Id, FdF.T))
    return L


def centre(L):
    """Sg of the one point -Sg the spectrum of L can pair about: -trace(L)/dim."""
    return -np.trace(L).real / d2


def palindrome_err(evals, Sg, tol=1e-11):
    """Hold the spectrum against its mirror image -(lambda + 2 Sg).

    Returns the largest distance from an eigenvalue to the nearest mirror image,
    how many eigenvalues find an image within tol with each image used once, and
    the total. If the spectrum pairs, all of them do. tol lies above the rounding
    of the rows printed here (below 1e-12), but a true miss can be smaller still
    and pass for a pair, so a printed count can be too high: exact arithmetic
    gives 8 where Test 2 prints 13, 5 where Test 4 (c) prints 9 and 0 where Test 3
    prints 2.
    """
    miss = np.abs(evals[:, None] + evals[None, :] + 2 * Sg)
    partner = maximum_bipartite_matching(csr_matrix(miss < tol),
                                         perm_type='column')
    return np.max(np.min(miss, axis=1)), int(np.sum(partner >= 0)), len(evals)


def cubes(L):
    """Sum of (lambda + Sg)^3 over the spectrum: zero if it pairs about -Sg.

    L is linear in gamma (g, the same on every qubit), in J, in a bond b on qubits
    1 and 2 and in the rate k of a channel there, the same both ways. So the sum is
    a cubic polynomial in them, exactly this one; J drops out:
      XZ                  3072 g k^2
      ZZ                  1536 k (b^2 + g^2)
      amplitude damping   48 k (32 b^2 + 4 g k - k^2)
      SWAP                96 k (24 b^2 - k^2)
    The first two are the third moment for Pauli-string jumps in
    experiments/nmr/THE_SODIUM_CHAIN.md. Not zero means broken, with no count and
    no tolerance. Zero alone does not mean paired.
    """
    A = L + centre(L) * np.eye(d2)
    return np.sum((A @ A) * A.T).real


def mutual_information_AB(rho_AB):
    """S(A) + S(B) - S(AB) where A = qubits 0,1 and B = qubits 2,3.
    rho_AB is 16x16 in the |q0 q1 q2 q3> basis.
    """
    def von_neumann(rho):
        evals = np.linalg.eigvalsh(rho)
        evals = evals[evals > 1e-15]
        return -np.sum(evals * np.log2(evals))

    # Partial trace over B (qubits 2,3) to get rho_A (4x4)
    # |q0 q1 q2 q3>: index = q0*8 + q1*4 + q2*2 + q3
    # Reshape as (dA, dB, dA, dB) where dA=4, dB=4
    # Index mapping: i = a*dB + b where a = q0*2+q1, b = q2*2+q3
    dA = 4; dB = 4
    rho_r = rho_AB.reshape(dA, dB, dA, dB)
    rho_A = np.trace(rho_r, axis1=1, axis2=3)  # trace over B
    rho_B = np.trace(rho_r, axis1=0, axis2=2)  # trace over A

    SA = von_neumann(rho_A)
    SB = von_neumann(rho_B)
    SAB = von_neumann(rho_AB)

    return SA + SB - SAB


def transient_mi(L, t=5.0):
    """MI between the halves at time t, starting from a Bell state on qubits (1,2).

    That state already holds 2 bits across the boundary at t = 0, so the number
    does not show whether anything has crossed; signals() does.
    """
    # |psi0> = (|0000> + |0110>) / sqrt(2) -- Bell on boundary
    psi0 = np.zeros(d, dtype=complex)
    psi0[0] = 1/np.sqrt(2)
    psi0[0b0110] = 1/np.sqrt(2)
    rho0 = np.outer(psi0, psi0.conj())
    rho0_vec = rho0.flatten()

    rho_t_vec = expm(L * t) @ rho0_vec
    rho_t = rho_t_vec.reshape(d, d)
    rho_t = (rho_t + rho_t.conj().T) / 2  # enforce Hermiticity

    # A valid density matrix has no negative eigenvalue
    assert np.min(np.linalg.eigvalsh(rho_t)) > -1e-10

    return max(0, mutual_information_AB(rho_t))


def signals(L, t=5.0):
    """How much one side's start shows on the other side alone at time t.

    One side starts in |00>, or with an excitation beside the boundary; the
    trace distance between the other side's two states. 0: it does not tell the
    two apart.
    Returns (A to B, B to A).
    """
    P = expm(L * t)
    out = []
    for excited, trace in ((0b0100, 'abac->bc'), (0b0010, 'abcb->ac')):
        sides = []
        for start in (0b0000, excited):
            rho0 = np.zeros((d, d), dtype=complex); rho0[start, start] = 1
            rho_t = (P @ rho0.flatten()).reshape(4, 4, 4, 4)
            sides.append(np.einsum(trace, rho_t))
        out.append(0.5 * np.sum(np.abs(np.linalg.eigvalsh(sides[0] - sides[1]))))
    return out


def coherence_to_population(L, t=5.0):
    """How much a coherence of qubit 1 shows in the population of qubit 2 at t.

    Qubit 1 starts in |+> or |->, then in |+i> or |-i>, the others in |0>.
    Returns the larger of the two differences of <Z> on qubit 2.
    """
    P = expm(L * t)
    z2 = np.diag(site_op(sz, 2)).real
    diffs = []
    for phase in (1, 1j):
        ends = []
        for sign in (1, -1):
            psi0 = np.zeros(d, dtype=complex)
            psi0[0], psi0[0b0100] = 1 / np.sqrt(2), sign * phase / np.sqrt(2)
            rho_t = (P @ np.outer(psi0, psi0.conj()).flatten()).reshape(d, d)
            ends.append(np.sum(z2 * np.diag(rho_t).real))
        diffs.append(abs(ends[0] - ends[1]))
    return max(diffs)


def steady_state_rho(L):
    """Extract steady state density matrix from Liouvillian."""
    evals, R = np.linalg.eig(L)
    k = np.argmin(np.abs(evals))
    rho_vec = R[:, k]
    rho = rho_vec.reshape(d, d)
    rho = rho / np.trace(rho)
    rho = (rho + rho.conj().T) / 2  # enforce Hermiticity
    return rho


# ============================================================
# BRIDGE CONSTRUCTION
# ============================================================
def build_mixed_bridge(gamma=0.1, J_A=1.0, J_B=1.0,
                       J_bridge=0.5, kappa=0.1,
                       bridge_dissipator='xz_boundary',
                       kappa_AB=None, kappa_BA=None):
    """Build the full mixed (Hamiltonian + dissipative) bridge Liouvillian.
    Returns L and its centre Sg.

    System A: qubits 0,1 with Heisenberg coupling J_A
    System B: qubits 2,3 with Heisenberg coupling J_B
    Bridge: Hamiltonian bond J_bridge on (1,2) + dissipative channel kappa
    """
    if kappa_AB is None: kappa_AB = kappa
    if kappa_BA is None: kappa_BA = kappa

    gammas = [gamma] * N

    # Internal Hamiltonians
    H_A = build_H_heisenberg([(0, 1)], J_A)
    H_B = build_H_heisenberg([(2, 3)], J_B)

    # Bridge Hamiltonian: Heisenberg coupling between boundary qubits 1-2
    H_bridge = build_H_heisenberg([(1, 2)], J_bridge)

    H_total = H_A + H_B + H_bridge

    # Build Liouvillian
    L = build_L_H(H_total) + build_L_D_zdeph(gammas)

    # Add dissipative bridge
    if kappa_AB > 0 or kappa_BA > 0:
        if bridge_dissipator == 'xz_boundary':
            # One letter on each side: X or Y on A's boundary qubit, Z on B's
            F1 = site_op(sx, 1) @ site_op(sz, 2)
            F2 = site_op(sy, 1) @ site_op(sz, 2)
            if kappa_AB > 0:
                L = add_lindblad_jump(L, F1, kappa_AB)
                L = add_lindblad_jump(L, F2, kappa_AB)
            F3 = site_op(sz, 1) @ site_op(sx, 2)
            F4 = site_op(sz, 1) @ site_op(sy, 2)
            if kappa_BA > 0:
                L = add_lindblad_jump(L, F3, kappa_BA)
                L = add_lindblad_jump(L, F4, kappa_BA)

        elif bridge_dissipator == 'zz_jump':
            F = site_op(sz, 1) @ site_op(sz, 2)
            L = add_lindblad_jump(L, F, (kappa_AB + kappa_BA) / 2)

        elif bridge_dissipator == 'amplitude_damping':
            # An excitation hops across: one side loses it, the other gains it
            down = (sx + 1j * sy) / 2  # |0><1|
            up = (sx - 1j * sy) / 2  # |1><0|
            if kappa_AB > 0:
                F1 = site_op(down, 1) @ site_op(up, 2)
                L = add_lindblad_jump(L, F1, kappa_AB)
            if kappa_BA > 0:
                F2 = site_op(up, 1) @ site_op(down, 2)
                L = add_lindblad_jump(L, F2, kappa_BA)

        elif bridge_dissipator == 'swap_dissipation':
            # Dissipative SWAP on qubits 1,2
            # |01><10| + |10><01| in the (qubit1, qubit2) subspace
            # Build as full 16x16 operator
            F = np.zeros((d, d), dtype=complex)
            for a0 in range(2):
                for a3 in range(2):
                    # |a0, 0, 1, a3><a0, 1, 0, a3|
                    bra = a0 * 8 + 1 * 4 + 0 * 2 + a3
                    ket = a0 * 8 + 0 * 4 + 1 * 2 + a3
                    F[ket, bra] = 1.0
                    F[bra, ket] = 1.0
            k_avg = (kappa_AB + kappa_BA) / 2
            if k_avg > 0:
                L = add_lindblad_jump(L, F, k_avg)

    return L, centre(L)


# ============================================================
# PAULI BASIS TOOLS (for Pi operator)
# ============================================================
all_idx = list(iprod(range(4), repeat=N))
num = 4 ** N  # 256

pmats = []
for idx in all_idx:
    m = PAULIS[idx[0]]
    for k in range(1, N):
        m = np.kron(m, PAULIS[idx[k]])
    pmats.append(m)

# Change-of-basis: Pauli <-> computational vectorized
V = np.zeros((d2, num), dtype=complex)
for a in range(num):
    V[:, a] = pmats[a].flatten()
V_inv = np.linalg.inv(V)

PI_PERM = {0: 1, 1: 0, 2: 3, 3: 2}
PI_SIGN = {0: 1, 1: 1, 2: 1j, 3: 1j}


def build_Pi_pauli(idx_list):
    n = len(idx_list)
    Pi = np.zeros((n, n), dtype=complex)
    idx_map = {idx: i for i, idx in enumerate(idx_list)}
    for b, idx_b in enumerate(idx_list):
        mapped = tuple(PI_PERM[i] for i in idx_b)
        sign = 1
        for i in idx_b:
            sign *= PI_SIGN[i]
        a = idx_map[mapped]
        Pi[a, b] = sign
    return Pi


def pi_conjugation_error(L, Pi_comp, Sg):
    """Largest entry of Pi L Pi^-1 + L + 2 Sg, relative to L."""
    E = Pi_comp @ L @ np.linalg.inv(Pi_comp) + L + 2 * Sg * np.eye(d2)
    return np.max(np.abs(E)) / max(np.max(np.abs(L)), 1)


# ============================================================
# TEST 1: THE MAP
# ============================================================
def run_test_1(gamma=0.1, J=1.0):
    log("=" * 70)
    log("TEST 1: THE MAP")
    log("=" * 70)
    log()
    log(f"J_A = J_B = {J}, gamma = {gamma} (all 4 qubits)")
    log(f"Sweep: J_bridge [0, 2.0] x kappa [0, 0.3], 20x20 = 400 points")
    log("Paired: eigenvalues that find a partner of their own within 1e-11. A true")
    log("miss can be smaller and pass for one, so a count can be too high. Err: the")
    log("largest distance from an eigenvalue to the nearest mirror image. Sum of cubes:")
    log("of (lambda + Sg)^3 over the spectrum, zero if it pairs.")
    log("MI: between the halves at t = 5, from a start that already holds 2 bits")
    log("there, a Bell pair on qubits 1 and 2 with the outer two in |0>")
    log()

    n_J = 20
    n_k = 20
    J_vals = np.linspace(0, 2.0, n_J)
    k_vals = np.linspace(0, 0.3, n_k)
    n_kept = 0  # palindromic points with kappa > 0, all models together

    # Storage for the map
    pal_err_map = np.zeros((n_k, n_J))
    pal_count_map = np.zeros((n_k, n_J))
    mi_map = np.zeros((n_k, n_J))
    xn_conserved_map = np.zeros((n_k, n_J), dtype=bool)

    # X^N parity superoperator
    XN = sx.copy()
    for k in range(1, N): XN = np.kron(XN, sx)
    XN_super = np.kron(XN, XN.conj())

    # Also run the 3 alternative dissipators
    dissipator_models = ['xz_boundary', 'zz_jump',
                         'amplitude_damping', 'swap_dissipation']

    for diss_model in dissipator_models:
        log(f"--- Dissipator model: {diss_model} ---")
        log()

        t_start = time.time()
        least_cubes = np.inf

        for ik, kappa in enumerate(k_vals):
            for ij, J_br in enumerate(J_vals):
                L, Sg = build_mixed_bridge(
                    gamma=gamma, J_A=J, J_B=J,
                    J_bridge=J_br, kappa=kappa,
                    bridge_dissipator=diss_model)

                evals = np.linalg.eigvals(L)

                # Palindrome check
                err, n_p, _ = palindrome_err(evals, Sg)
                pal_err_map[ik, ij] = err
                pal_count_map[ik, ij] = n_p
                if kappa > 0:
                    least_cubes = min(least_cubes, abs(cubes(L)))

                # X^N parity
                comm = np.max(np.abs(XN_super @ L - L @ XN_super))
                xn_conserved_map[ik, ij] = (comm < 1e-10)

                # Transient mutual information (t=5)
                mi_map[ik, ij] = transient_mi(L, t=5.0)

        elapsed = time.time() - t_start
        log(f"Sweep completed in {elapsed:.1f}s")
        log()

        kept = pal_count_map == d2
        n_kept += int(np.sum(kept[1:]))
        log(f"Palindromic points (256/256): {np.sum(kept)}/{n_J*n_k}, "
            f"of them with kappa > 0: {np.sum(kept[1:])}")
        log(f"Sum of cubes, smallest size at kappa > 0: {least_cubes:.1e}")
        log(f"X^N parity conserved: {np.sum(xn_conserved_map)}/{n_J*n_k}")
        log()

        # The map as ASCII heatmap (palindrome count)
        log("--- Map: eigenvalues that find a partner ---")
        log("# all 256, + above 230, o above 128, . above 25, blank fewer")
        log(f"Rows = kappa (bottom={k_vals[0]:.2f}, top={k_vals[-1]:.2f})")
        log(f"Cols = J_bridge (left={J_vals[0]:.2f}, right={J_vals[-1]:.2f})")
        log()

        # Compress to symbols
        for ik in range(n_k - 1, -1, -1):
            row = ""
            for ij in range(n_J):
                cnt = pal_count_map[ik, ij]
                if cnt == d2:
                    row += "#"  # full palindrome
                elif cnt > d2 * 0.9:
                    row += "+"
                elif cnt > d2 * 0.5:
                    row += "o"
                elif cnt > d2 * 0.1:
                    row += "."
                else:
                    row += " "
            log(f"  k={k_vals[ik]:.3f} |{row}|")
        log(f"          {''.join(['-'] * n_J)}")
        log()

        # MI heatmap
        log("--- Map: mutual information ---")
        log("# above 0.1, + above 0.01, . above 0.001, blank less")
        for ik in range(n_k - 1, -1, -1):
            row = ""
            for ij in range(n_J):
                mi = mi_map[ik, ij]
                if mi > 0.1:
                    row += "#"
                elif mi > 0.01:
                    row += "+"
                elif mi > 0.001:
                    row += "."
                else:
                    row += " "
            log(f"  k={k_vals[ik]:.3f} |{row}|")
        log(f"          {''.join(['-'] * n_J)}")
        log()

        # The bottom row of the map
        log("--- kappa = 0: the bond alone ---")
        log(f"{'J_bridge':>10}  {'Paired':>8}  {'Err':>10}  {'MI':>10}")
        log("-" * 45)
        for ij in range(n_J):
            log(f"{J_vals[ij]:>10.4f}  "
                f"{int(pal_count_map[0,ij]):>4}/{d2}  "
                f"{pal_err_map[0,ij]:>10.2e}  "
                f"{mi_map[0,ij]:>10.6f}")
        log()

        # The left column of the map
        log("--- J_bridge = 0: the jumps alone ---")
        log(f"{'kappa':>10}  {'Paired':>8}  {'Err':>10}  {'MI':>10}")
        log("-" * 45)
        for ik in range(n_k):
            log(f"{k_vals[ik]:>10.4f}  "
                f"{int(pal_count_map[ik,0]):>4}/{d2}  "
                f"{pal_err_map[ik,0]:>10.2e}  "
                f"{mi_map[ik,0]:>10.6f}")
        log()

    return n_kept


# ============================================================
# TEST 3: BIDIRECTIONALITY IN THE MIXED BRIDGE
# ============================================================
def run_test_3(gamma=0.1, J=1.0, J_br_0=1.0, kappa_0=0.1):
    log("=" * 70)
    log("TEST 3: BIDIRECTIONALITY IN THE MIXED BRIDGE")
    log("=" * 70)
    log()
    log(f"Operating point: J_bridge={J_br_0}, kappa_0={kappa_0}")
    log("kAB: rate of the hop from A to B, and of X1 Z2 and Y1 Z2. kBA: of the hop")
    log("back, and of Z1 X2 and Z1 Y2. zz_jump and swap_dissipation are one jump")
    log("each, so only the mean of the two enters.")
    log()

    configs = {
        'symmetric':       (kappa_0, kappa_0),
        'asymmetric_mild': (1.2 * kappa_0, 0.8 * kappa_0),
        'asymmetric_strong': (2 * kappa_0, 0),
        'reversed':        (0, 2 * kappa_0),
    }

    dissipators = ['xz_boundary', 'zz_jump',
                   'amplitude_damping', 'swap_dissipation']

    for diss in dissipators:
        log(f"--- Dissipator: {diss} ---")
        log()
        log(f"{'Config':>18}  {'kAB':>6}  {'kBA':>6}  "
            f"{'Paired':>8}  {'Err':>10}  {'MI':>10}  {'Sg':>8}")
        log("-" * 75)

        for cname, (kAB, kBA) in configs.items():
            L, Sg = build_mixed_bridge(
                gamma=gamma, J_A=J, J_B=J,
                J_bridge=J_br_0, kappa=kappa_0,
                bridge_dissipator=diss,
                kappa_AB=kAB, kappa_BA=kBA)

            err, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
            mi = transient_mi(L, t=5.0)

            pal_tag = "YES" if n_p == d2 else f"{n_p}/{d2}"
            log(f"{cname:>18}  {kAB:>6.3f}  {kBA:>6.3f}  "
                f"{pal_tag:>8}  {err:>10.2e}  "
                f"{mi:>10.6f}  {Sg:>8.4f}")

        log()

    # From equal to unequal kappa in small steps
    log("--- From equal to unequal kappa (xz_boundary, J_bridge=1.0) ---")
    log()
    log(f"{'Ratio':>8}  {'kAB':>6}  {'kBA':>6}  "
        f"{'Paired':>8}  {'Err':>10}  {'MI':>10}")
    log("-" * 55)

    ratios = np.linspace(1.0, 5.0, 20)
    for ratio in ratios:
        kAB = kappa_0 * ratio / (1 + ratio) * 2
        kBA = kappa_0 * 2 / (1 + ratio)
        # Keeps kAB + kBA = 2*kappa_0
        L, Sg = build_mixed_bridge(
            gamma=gamma, J_A=J, J_B=J,
            J_bridge=J_br_0, kappa=kappa_0,
            bridge_dissipator='xz_boundary',
            kappa_AB=kAB, kappa_BA=kBA)

        err, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
        mi = transient_mi(L, t=5.0)

        log(f"{ratio:>8.2f}  {kAB:>6.3f}  {kBA:>6.3f}  "
            f"{n_p:>4}/{d2}  {err:>10.2e}  {mi:>10.6f}")

    log()


# ============================================================
# TEST 4: Pi IN THE MIXED BRIDGE
# ============================================================
def run_test_4(gamma=0.1, J=1.0):
    log("=" * 70)
    log("TEST 4: Pi IN THE MIXED BRIDGE")
    log("=" * 70)
    log()

    # Build Pi_chain in computational basis
    Pi_pauli = build_Pi_pauli(all_idx)
    Pi_comp = V @ Pi_pauli @ V_inv

    # Build Pi_A x Pi_B
    all_idx_2 = list(iprod(range(4), repeat=2))
    Pi_2 = np.zeros((16, 16), dtype=complex)
    idx_map_2 = {idx: i for i, idx in enumerate(all_idx_2)}
    for b, idx_b in enumerate(all_idx_2):
        mapped = tuple(PI_PERM[i] for i in idx_b)
        sign = 1
        for i in idx_b: sign *= PI_SIGN[i]
        a = idx_map_2[mapped]
        Pi_2[a, b] = sign
    Pi_AB_pauli = np.kron(Pi_2, Pi_2)
    Pi_AB_comp = V @ Pi_AB_pauli @ V_inv

    # X^N parity
    XN = sx.copy()
    for k in range(1, N): XN = np.kron(XN, sx)
    XN_super = np.kron(XN, XN.conj())

    # Pi acts site by site, so Pi_A x Pi_B is Pi_chain
    log(f"||Pi_A x Pi_B - Pi_chain|| = "
        f"{np.max(np.abs(Pi_AB_comp - Pi_comp)):.2e}")
    log("PiErr: largest entry of Pi L Pi^-1 + L + 2 Sg, relative to L. Where the")
    log("spectrum does not pair, no other Pi can do it either.")
    log("Jumps: xz_boundary")
    log()

    # Slice a) J_bridge=0, kappa swept (pure dissipation)
    log("--- Slice (a): J_bridge = 0, kappa swept: the jumps alone ---")
    log()
    log(f"{'kappa':>8}  {'PiErr':>10}  "
        f"{'Paired':>8}  {'Sg':>8}  {'X^N':>5}")
    log("-" * 47)

    for kappa in np.linspace(0, 0.3, 15):
        L, Sg = build_mixed_bridge(gamma=gamma, J_bridge=0, kappa=kappa)
        err_pi = pi_conjugation_error(L, Pi_comp, Sg)
        _, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
        comm_xn = np.max(np.abs(XN_super @ L - L @ XN_super))

        log(f"{kappa:>8.4f}  {err_pi:>10.2e}  "
            f"{n_p:>4}/{d2}  {Sg:>8.4f}  "
            f"{'Y' if comm_xn < 1e-10 else 'N':>5}")
    log()

    # Slice b) kappa=0, J_bridge swept (pure Hamiltonian)
    log("--- Slice (b): kappa = 0, J_bridge swept: the bond alone ---")
    log()
    log(f"{'J_br':>8}  {'PiErr':>10}  "
        f"{'Paired':>8}  {'Sg':>8}  {'X^N':>5}")
    log("-" * 47)

    for J_br in np.linspace(0, 2.0, 15):
        L, Sg = build_mixed_bridge(gamma=gamma, J_bridge=J_br, kappa=0)
        err_pi = pi_conjugation_error(L, Pi_comp, Sg)
        _, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
        comm_xn = np.max(np.abs(XN_super @ L - L @ XN_super))

        log(f"{J_br:>8.4f}  {err_pi:>10.2e}  "
            f"{n_p:>4}/{d2}  {Sg:>8.4f}  "
            f"{'Y' if comm_xn < 1e-10 else 'N':>5}")
    log()

    # Slice c) J_bridge = kappa, both swept (diagonal)
    log("--- Slice (c): J_bridge = kappa, both swept ---")
    log()
    log(f"{'J=k':>8}  {'PiErr':>10}  "
        f"{'Paired':>8}  {'Sg':>8}  {'X^N':>5}")
    log("-" * 47)

    for val in np.linspace(0, 0.3, 15):
        L, Sg = build_mixed_bridge(gamma=gamma, J_bridge=val, kappa=val)
        err_pi = pi_conjugation_error(L, Pi_comp, Sg)
        _, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
        comm_xn = np.max(np.abs(XN_super @ L - L @ XN_super))

        log(f"{val:>8.4f}  {err_pi:>10.2e}  "
            f"{n_p:>4}/{d2}  {Sg:>8.4f}  "
            f"{'Y' if comm_xn < 1e-10 else 'N':>5}")
    log()


# ============================================================
# TEST 2: HOW THE PAIRS PART
# ============================================================
def run_test_2(gamma=0.1):
    log("=" * 70)
    log("TEST 2: HOW THE PAIRS PART AS KAPPA GROWS")
    log("=" * 70)
    log()

    for label, kappas in [("kappa from 0 to 0.5", np.linspace(0, 0.5, 50)),
                          ("the first steps", np.linspace(0, 0.023, 40))]:
        log(f"--- xz_boundary, J_bridge=1.0, {label} ---")
        log()
        log(f"{'kappa':>10}  {'Paired':>8}  {'Err':>10}  {'Err/kappa':>10}  "
            f"{'Sg':>8}")
        log("-" * 54)

        for kappa in kappas:
            L, Sg = build_mixed_bridge(gamma=gamma, J_bridge=1.0, kappa=kappa)
            err, n_p, _ = palindrome_err(np.linalg.eigvals(L), Sg)
            slope = f"{err / kappa:.3f}" if kappa > 0 else "-"

            log(f"{kappa:>10.5f}  {n_p:>4}/{d2}  {err:>10.2e}  {slope:>10}  "
                f"{Sg:>8.4f}")
        log()

    # Who keeps a partner?
    log("--- Values that keep a partner ---")
    log()
    log("On the centre line, Re lambda = -Sg, the mirror image of a value is its")
    log("complex conjugate, and every spectrum here holds that. The nearest miss is")
    log("the smallest among the values off the line.")
    log()
    log(f"{'kappa':>10}  {'Paired':>8}  {'On the line':>11}  {'Nearest miss':>12}")
    log("-" * 48)
    for kappa in (0.004, 0.05, 0.1, 0.3):
        L, Sg = build_mixed_bridge(gamma=gamma, J_bridge=1.0, kappa=kappa)
        evals = np.linalg.eigvals(L)
        _, n_p, _ = palindrome_err(evals, Sg)
        on_line = np.abs(evals.real + Sg) < 1e-12
        miss = np.abs(evals[:, None] + evals[None, :] + 2 * Sg).min(axis=1)
        log(f"{kappa:>10.3f}  {n_p:>4}/{d2}  {np.sum(on_line):>11}  "
            f"{miss[~on_line].min():>12.1e}")
    log()


# ============================================================
# TEST 5: CAN KAPPA BE READ?
# ============================================================
def run_test_5(gamma=0.1, J_br=1.0, kappa=0.05):
    log("=" * 70)
    log("TEST 5: CAN KAPPA BE READ?")
    log("=" * 70)
    log()

    # Build reference system
    L_ref, Sg = build_mixed_bridge(gamma=gamma, J_bridge=J_br, kappa=kappa)
    _, n_p, _ = palindrome_err(np.linalg.eigvals(L_ref), Sg)

    log(f"Reference: xz_boundary, J_bridge={J_br}, kappa={kappa}")
    log(f"Eigenvalues with a partner: {n_p}/{d2}")
    log()

    # Initial states
    up = np.array([1, 0], dtype=complex)
    dn = np.array([0, 1], dtype=complex)

    def kron_list(vecs):
        r = vecs[0]
        for v in vecs[1:]: r = np.kron(r, v)
        return r

    test_states = {}
    test_states['|0110>'] = kron_list([up, dn, dn, up])
    test_states['|0100>'] = kron_list([up, dn, up, up])
    test_states['|0010>'] = kron_list([up, up, dn, up])
    test_states['|0000>'] = kron_list([up, up, up, up])

    # Bell on boundary qubits
    bell_12 = np.zeros(d, dtype=complex)
    bell_12[0] = 1/np.sqrt(2)
    bell_12[0b0110] = 1/np.sqrt(2)
    test_states['Bell(12)|00>'] = bell_12

    # GHZ
    ghz = np.zeros(d, dtype=complex)
    ghz[0] = 1/np.sqrt(2); ghz[d-1] = 1/np.sqrt(2)
    test_states['GHZ'] = ghz

    # Distinguishability: vary kappa slightly
    kappa_pert = kappa + 0.01
    L_pert, _ = build_mixed_bridge(gamma=gamma, J_bridge=J_br, kappa=kappa_pert)

    t_measure = np.linspace(0.5, 30, 60)

    log("--- Distinguishability: reference kappa vs kappa+0.01 ---")
    log("Hilbert-Schmidt distance between the two states of the four qubits")
    log()
    log(f"{'State':>14}  {'t_max':>8}  {'max_dist':>10}  "
        f"{'t=1':>8}  {'t=5':>8}  {'t=10':>8}")
    log("-" * 60)

    # One propagator per time serves every start
    starts = np.array([np.outer(psi0, psi0.conj()).flatten()
                       for psi0 in test_states.values()]).T
    all_dists = np.array([
        np.linalg.norm((expm(L_ref * t) - expm(L_pert * t)) @ starts, axis=0)
        for t in t_measure])

    for sname, dists in zip(test_states, all_dists.T):
        max_dist = np.max(dists)
        t_max = t_measure[np.argmax(dists)]
        d1 = dists[np.argmin(np.abs(t_measure - 1))]
        d5 = dists[np.argmin(np.abs(t_measure - 5))]
        d10 = dists[np.argmin(np.abs(t_measure - 10))]

        log(f"{sname:>14}  {t_max:>8.2f}  {max_dist:>10.6f}  "
            f"{d1:>8.6f}  {d5:>8.6f}  {d10:>8.6f}")

    log()

    # Fisher information for kappa sensitivity
    log("--- Fisher information for kappa at t=5 ---")
    log("F(kappa): read from the 16 populations. Sensitivity: Hilbert-Schmidt norm")
    log("of d rho / d kappa.")
    log()

    dg = 1e-5
    t_fish = 5.0
    P_below, P_at, P_above = [
        expm(build_mixed_bridge(gamma=gamma, J_bridge=J_br, kappa=k)[0] * t_fish)
        for k in (kappa - dg, kappa, kappa + dg)]

    log(f"{'State':>14}  {'F(kappa)':>12}  {'Sensitivity':>12}")
    log("-" * 42)

    for sname, start in zip(test_states, starts.T):
        p0 = np.real(np.diag((P_at @ start).reshape(d, d)))
        drho = ((P_above - P_below) @ start).reshape(d, d) / (2 * dg)
        dp = np.real(np.diag(drho))
        seen = p0 > 1e-12
        fisher = np.sum(dp[seen] ** 2 / p0[seen])
        log(f"{sname:>14}  {fisher:>12.4f}  {np.linalg.norm(drho):>12.4f}")

    log()


# ============================================================
# TEST 6: JUMPS THAT KEEP THE PALINDROME
# ============================================================
def run_test_6(gamma=0.1, J=1.0, kappa=0.1):
    """Jumps that square to one, sums of signed Pauli strings on qubits 1 and 2.

    The identity sits at the eigenvalue 0. For traceless jumps, as all here but the
    plain swap, its partner is an operator W that commutes with H and anticommutes
    with every jump. An invertible W pairs the whole spectrum
    (docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md).
    """
    log("=" * 70)
    log("TEST 6: JUMPS ACROSS THE BOUNDARY THAT KEEP THE PALINDROME")
    log("=" * 70)
    log()
    log(f"gamma = {gamma}, kappa = {kappa}. A jump is the sum of its strings over the")
    log("root of their number, and each one here squares to one. W: every string of")
    log("one letter X or Y per qubit that commutes with each Heisenberg bond (one")
    log("letter at both ends) and anticommutes with every string of every jump.")
    log("One such W is enough.")
    log("swap: the two qubits trade places. The two rows below it do the same with")
    log("|11> -> -|11>, the second of them also with |01> -> -i|10>, |10> -> i|01>.")
    log("Y1 to Z2: that exchange with qubit 1 turned a quarter about X before it and")
    log("back after it, so that Y of qubit 1 arrives as Z of qubit 2. X1 to Z2: the")
    log("same about Y, for X of qubit 1.")
    log("A to B, B to A: how much one side's start, |00> or an excitation beside the")
    log("boundary, shows on the other alone at t = 5 (trace distance). Phase: how much")
    log("a coherence of qubit 1 shows in <Z> of qubit 2 then (|+> against |->, |+i>")
    log("against |-i>, the larger difference).")
    log()

    def odd(string, w):
        """Does the string on qubits 1, 2 anticommute with the colouring w?"""
        return sum(p not in ('I', c)
                   for p, c in zip(string.lstrip('-'), w[1:3])) % 2 == 1

    def colourings(jumps, bonds):
        return [''.join(w) for w in iprod('XY', repeat=N)
                if all(w[i] == w[j] for i, j in bonds)
                and all(odd(s, w) for strings in jumps for s in strings)]

    cases = {
        'no jump':              [],
        'X1Z2':                 [['XZ']],
        'Y1Z2':                 [['YZ']],
        'X1Z2, Z1X2':           [['XZ'], ['ZX']],
        'X1Z2, Y1Z2':           [['XZ'], ['YZ']],
        'X1X2, Y1Y2':           [['XX'], ['YY']],
        'Z1Z2':                 [['ZZ']],
        'XZ, YZ, ZX, ZY':       [['XZ'], ['YZ'], ['ZX'], ['ZY']],
        'swap':                 [['II', 'XX', 'YY', 'ZZ']],
        'swap, minus on |11>':  [['ZI', 'IZ', 'XX', 'YY']],
        'and phases -i, i':     [['ZI', 'IZ', 'XY', '-YX']],
        'Y1 to Z2':             [['YI', 'IZ', 'XY', 'ZX']],
        'X1 to Z2':             [['XI', 'IZ', '-YX', '-ZY']],
        'Y1 to Z2, X1 to Z2':   [['YI', 'IZ', 'XY', 'ZX'],
                                 ['XI', 'IZ', '-YX', '-ZY']],
    }
    letter = {'I': I2, 'X': sx, 'Y': sy, 'Z': sz}

    log(f"{'Jumps':>20}  {'J_bridge':>8}  {'Paired':>8}  {'Err':>9}  "
        f"{'A to B':>7}  {'B to A':>7}  {'Phase':>7}  W")
    log("-" * 87)

    for name, jumps in cases.items():
        for J_br in (0.0, 1.0):
            L, _ = build_mixed_bridge(gamma=gamma, J_A=J, J_B=J,
                                      J_bridge=J_br, kappa=0)
            for strings in jumps:
                F = sum(site_op(letter[a], 1) @ site_op(letter[b], 2)
                        * (-1 if s.startswith('-') else 1)
                        for s in strings for a, b in [s.lstrip('-')]
                        ) / np.sqrt(len(strings))
                assert np.array_equal(F @ F, np.eye(d))
                L = add_lindblad_jump(L, F, kappa)
            err, n_p, _ = palindrome_err(np.linalg.eigvals(L), centre(L))
            to_B, to_A = signals(L)
            bonds = [(0, 1), (2, 3)] + ([(1, 2)] if J_br else [])
            log(f"{name:>20}  {J_br:>8.1f}  {n_p:>4}/{d2}  {err:>9.2e}  "
                f"{to_B:>7.4f}  {to_A:>7.4f}  "
                f"{coherence_to_population(L):>7.4f}  "
                f"{' '.join(colourings(jumps, bonds)) or '-'}")

    log()


# ============================================================
# MAIN
# ============================================================
if __name__ == "__main__":
    t0 = time.time()
    log("The Mixed Bridge: a Hamiltonian Bond and Dissipative Jumps Together")
    log(f"Started: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"N={N}, d={d}, d^2={d2}")
    log()

    # --- TEST 1: The map ---
    t1 = time.time()
    n_kept = run_test_1()
    log(f"[Test 1 completed in {time.time() - t1:.1f}s]")
    log()

    # --- TEST 3: Bidirectionality ---
    t3 = time.time()
    run_test_3()
    log(f"[Test 3 completed in {time.time() - t3:.1f}s]")
    log()

    # --- TEST 4: Pi operator ---
    t4 = time.time()
    run_test_4()
    log(f"[Test 4 completed in {time.time() - t4:.1f}s]")
    log()

    # --- TEST 2: How the pairs part ---
    t2 = time.time()
    run_test_2()
    log(f"[Test 2 completed in {time.time() - t2:.1f}s]")
    log()

    # --- TEST 5: Reading kappa ---
    t5 = time.time()
    run_test_5(J_br=1.0, kappa=0.05)
    log(f"[Test 5 completed in {time.time() - t5:.1f}s]")
    log()

    # --- TEST 6: Jumps that keep the palindrome ---
    t6 = time.time()
    run_test_6()
    log(f"[Test 6 completed in {time.time() - t6:.1f}s]")
    log()

    # ============================================================
    # OVERALL SUMMARY
    # ============================================================
    log("=" * 70)
    log("OVERALL SUMMARY")
    log("=" * 70)
    log()
    log("Test 1: Map over (J_bridge, kappa)")
    log(f"  Points with kappa > 0 that keep the palindrome, "
        f"four models together: {n_kept}")
    log()
    log("Test 3: Bidirectionality in the mixed bridge")
    log("  Equal, unequal and one-way kappa beside a Hamiltonian bond")
    log()
    log("Test 4: Pi operator")
    log("  Pi_chain against L")
    log()
    log("Test 2: How the pairs part")
    log("  The largest miss as kappa grows")
    log()
    log("Test 5: Reading kappa")
    log("  Fisher information about kappa")
    log()
    log("Test 6: Jumps across the boundary that keep the palindrome")
    log()
    log(f"Total runtime: {time.time() - t0:.1f}s")
    log(f"Results: {OUT_PATH}")
    _outf.close()
