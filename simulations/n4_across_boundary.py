#!/usr/bin/env python3
"""
N=4 Across the Boundary: Two N=2 Systems Meeting
====================================================
Test 1: Baseline comparison (chain vs isolated vs bridge)
Test 3: Equal, unequal and one-way kappa
Test 2: How the pairs part as the bridge opens (kappa sweep)
Test 4: Which values move when the bridge opens
Test 5: Does the bridge have a Pi?

The palindrome pairs the eigenvalues of L about one point -Sg. If they pair,
their mean is that point, and their mean is trace(L)/dim. So there is one
centre to score at, Sg = -trace(L)/dim, and nothing to search for.

Script: simulations/n4_across_boundary.py
Output: simulations/results/n4_across_boundary.txt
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
                        "results", "n4_across_boundary.txt")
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


def site_op(op, k, N=4):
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
    """Hamiltonian superoperator in computational vectorized basis."""
    Id = np.eye(d)
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def build_L_D_zdeph(gammas):
    """Z-dephasing dissipator for given per-site gammas."""
    L_D = np.zeros((d2, d2), dtype=complex)
    for k in range(N):
        Zk = site_op(sz, k)
        L_D += gammas[k] * (np.kron(Zk, Zk.conj()) - np.eye(d2))
    return L_D


def add_lindblad_jump(L, F, kappa):
    """Add Lindblad term kappa*(F rho F^dag - 0.5{F^dag F, rho}) to L."""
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
    the total. If the spectrum pairs, all of them do. In the rows printed here tol
    lies above the rounding (below 1e-12) and below the smallest true miss
    (5.9e-9), so the counts are exact.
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


def signal_AB(L, t=5.0):
    """How much A's start shows on B alone at time t.

    A starts in |00>, or in |01> with the excitation beside the boundary; the
    trace distance between B's two states. 0: B does not tell the two apart.
    """
    P = expm(L * t)
    sides = []
    for start in (0b0000, 0b0100):
        rho0 = np.zeros((d, d), dtype=complex); rho0[start, start] = 1
        rho_t = (P @ rho0.flatten()).reshape(4, 4, 4, 4)
        sides.append(np.einsum('abac->bc', rho_t))
    return 0.5 * np.sum(np.abs(np.linalg.eigvalsh(sides[0] - sides[1])))


def build_bridge_jumps(model, kappa_AB, kappa_BA):
    """Build cross-boundary jump operators and their kappas.
    Boundary qubits: 1 (from pair A) and 2 (from pair B).
    Returns list of (F, kappa) tuples.
    """
    jumps = []

    if model == 'xz_boundary':
        # One letter on each side: X or Y on A's boundary qubit, Z on B's
        # F = X_1 tensor Z_2  and  Y_1 tensor Z_2
        F1 = site_op(sx, 1) @ site_op(sz, 2)
        F2 = site_op(sy, 1) @ site_op(sz, 2)
        jumps.append((F1, kappa_AB))
        jumps.append((F2, kappa_AB))
        # Reverse: B -> A
        F3 = site_op(sz, 1) @ site_op(sx, 2)
        F4 = site_op(sz, 1) @ site_op(sy, 2)
        jumps.append((F3, kappa_BA))
        jumps.append((F4, kappa_BA))

    elif model == 'zz_jump':
        # Z_1 Z_2, one jump for both directions
        F = site_op(sz, 1) @ site_op(sz, 2)
        jumps.append((F, (kappa_AB + kappa_BA) / 2))

    elif model == 'amplitude_damping':
        # An excitation hops across: one side loses it, the other gains it
        down = (sx + 1j * sy) / 2  # |0><1|
        up = (sx - 1j * sy) / 2  # |1><0|
        # From A to B
        F1 = site_op(down, 1) @ site_op(up, 2)
        jumps.append((F1, kappa_AB))
        # From B to A
        F2 = site_op(up, 1) @ site_op(down, 2)
        jumps.append((F2, kappa_BA))

    elif model == 'xx_yy_boundary':
        # XX and YY across the boundary, two jumps
        F1 = site_op(sx, 1) @ site_op(sx, 2)
        F2 = site_op(sy, 1) @ site_op(sy, 2)
        jumps.append((F1, kappa_AB))
        jumps.append((F2, kappa_AB))

    elif model == 'pure_dephasing_cross':
        # Extra Z-dephasing on the two boundary qubits, nothing across
        # Z on A boundary (qubit 1)
        F1 = site_op(sz, 1)
        jumps.append((F1, kappa_AB))
        # Z on B boundary (qubit 2)
        F2 = site_op(sz, 2)
        jumps.append((F2, kappa_BA))

    return jumps


def build_system(system_type, gamma=0.05, J=1.0, kappa=0.05,
                 bridge_model='xz_boundary',
                 kappa_AB=None, kappa_BA=None):
    """Build the Liouvillian of a system type. Returns L and its centre Sg."""
    if kappa_AB is None: kappa_AB = kappa
    if kappa_BA is None: kappa_BA = kappa

    gammas = [gamma] * N

    if system_type == 'chain':
        # Standard N=4 chain: 0-1-2-3
        bonds = [(0,1), (1,2), (2,3)]
        H = build_H_heisenberg(bonds, J)
        L = build_L_H(H) + build_L_D_zdeph(gammas)
        return L, centre(L)

    elif system_type == 'isolated':
        # Two isolated pairs: (0,1) and (2,3)
        bonds_A = [(0,1)]
        bonds_B = [(2,3)]
        H = build_H_heisenberg(bonds_A, J) + build_H_heisenberg(bonds_B, J)
        L = build_L_H(H) + build_L_D_zdeph(gammas)
        return L, centre(L)

    elif system_type == 'bridge':
        # Two pairs with dissipative bridge
        bonds_A = [(0,1)]
        bonds_B = [(2,3)]
        H = build_H_heisenberg(bonds_A, J) + build_H_heisenberg(bonds_B, J)
        L = build_L_H(H) + build_L_D_zdeph(gammas)
        # Add bridge coupling
        jumps = build_bridge_jumps(bridge_model, kappa_AB, kappa_BA)
        for F, k in jumps:
            if k > 0:
                L = add_lindblad_jump(L, F, k)
        return L, centre(L)


# ============================================================
# TEST 1: BASELINE COMPARISON
# ============================================================
def run_test_1(gamma=0.05, J=1.0):
    log("=" * 70)
    log("TEST 1: BASELINE COMPARISON")
    log("=" * 70)
    log()
    log(f"N=4, gamma={gamma}, J={J}")
    log()

    systems = {
        'chain':    ('Standard N=4 chain (0-1-2-3)', 'chain'),
        'isolated': ('Two isolated N=2 pairs (0-1)(2-3)', 'isolated'),
    }

    # Add bridge with different coupling models
    bridge_models = ['xz_boundary', 'zz_jump', 'amplitude_damping',
                     'xx_yy_boundary', 'pure_dephasing_cross']

    results = {}

    for label, (desc, stype) in systems.items():
        L, Sg = build_system(stype, gamma, J)
        evals = np.linalg.eigvals(L)
        err, n_p, n_t = palindrome_err(evals, Sg)
        rates = -evals.real
        n_ss = int(np.sum(np.abs(rates) < 1e-8))
        unique_rates = len(np.unique(np.round(rates, 9)))

        results[label] = evals

        log(f"--- {desc} ---")
        log(f"Sg = {Sg:.4f}")
        log(f"Palindrome: {n_p}/{n_t}, err = {err:.2e}")
        log(f"Steady states: {n_ss}")
        log(f"Distinct rates: {unique_rates}")
        log(f"Rate range: [{np.min(rates):.6f}, {np.max(rates):.6f}]")
        log()

    # Bridge models
    log("--- Bridge coupling models (kappa = gamma = 0.05, symmetric) ---")
    log("Paired: eigenvalues that find a partner of their own. MaxErr: the largest")
    log("distance from an eigenvalue to the nearest mirror image. Cubes: the sum of")
    log("(lambda + Sg)^3, zero if the spectrum pairs. Signal: how much A's start,")
    log("|00> or |01>, shows on B alone at t = 5 (trace distance).")
    log()

    log(f"{'Model':>22}  {'Paired':>8}  {'MaxErr':>10}  {'Cubes':>8}  {'Sg':>7}  "
        f"{'Signal':>7}  {'Steady':>7}  {'Rates':>6}  {'Rate range':>20}")
    log("-" * 108)

    for model in bridge_models:
        L, Sg = build_system('bridge', gamma, J, kappa=gamma,
                             bridge_model=model)
        evals = np.linalg.eigvals(L)
        err, n_p, _ = palindrome_err(evals, Sg)

        rates = -evals.real
        n_ss = int(np.sum(np.abs(rates) < 1e-8))
        unique_rates = len(np.unique(np.round(rates, 9)))

        results[f'bridge_{model}'] = evals

        log(f"{model:>22}  {n_p:>4}/{d2}  {err:>10.2e}  {cubes(L):>8.0e}  {Sg:>7.4f}  "
            f"{signal_AB(L):>7.4f}  {n_ss:>7}  {unique_rates:>6}  "
            f"[{np.min(rates):.4f}, {np.max(rates):.4f}]")

        if n_p == d2:
            log("  -> PALINDROMIC")

    log()
    return results


# ============================================================
# TEST 3: EQUAL, UNEQUAL AND ONE-WAY KAPPA
# ============================================================
def run_test_3(gamma=0.05, J=1.0):
    log("=" * 70)
    log("TEST 3: EQUAL, UNEQUAL AND ONE-WAY KAPPA")
    log("=" * 70)
    log()
    log("kAB: rate of the hop from A to B, of X1 Z2 and Y1 Z2, of the extra Z1. kBA:")
    log("of the hop back, of Z1 X2 and Z1 Y2, of the extra Z2. zz_jump is one jump,")
    log("so only the mean of the two enters.")
    log()

    configs = {
        'symmetric':    (0.05, 0.05),
        'asymmetric':   (0.07, 0.03),
        'one_way_AB':   (0.10, 0.00),
        'one_way_BA':   (0.00, 0.10),
        'strong_sym':   (0.20, 0.20),
        'weak_sym':     (0.01, 0.01),
    }

    models_to_test = ['zz_jump', 'pure_dephasing_cross',
                      'amplitude_damping', 'xz_boundary']

    for model in models_to_test:
        log(f"--- Bridge model: {model} ---")
        log()
        log(f"{'Config':>14}  {'kAB':>5}  {'kBA':>5}  "
            f"{'Paired':>8}  {'MaxErr':>10}  {'Sg':>8}  {'Steady':>7}")
        log("-" * 72)

        for cname, (kAB, kBA) in configs.items():
            L, Sg = build_system('bridge', gamma, J,
                                 bridge_model=model,
                                 kappa_AB=kAB, kappa_BA=kBA)
            evals = np.linalg.eigvals(L)
            err, n_p, _ = palindrome_err(evals, Sg)
            n_ss = int(np.sum(np.abs(evals.real) < 1e-8))

            pal_tag = "YES" if n_p == d2 else f"{n_p}/{d2}"
            log(f"{cname:>14}  {kAB:>5.2f}  {kBA:>5.2f}  "
                f"{pal_tag:>8}  {err:>10.2e}  {Sg:>8.4f}  {n_ss:>7}")

        log()


# ============================================================
# TEST 2: HOW THE PAIRS PART (KAPPA SWEEP)
# ============================================================
def run_test_2(gamma=0.05, J=1.0):
    log("=" * 70)
    log("TEST 2: HOW THE PAIRS PART (KAPPA SWEEP)")
    log("=" * 70)
    log()

    kappas = np.concatenate([np.array([0]),
                             np.logspace(-4, np.log10(gamma), 15),
                             np.linspace(gamma, 5*gamma, 10)])
    kappas = np.unique(np.round(kappas, 6))

    model = 'zz_jump'
    log(f"Model: {model}")
    log()

    log(f"{'kappa':>10}  {'Paired':>8}  {'MaxErr':>10}  {'Sg':>8}")
    log("-" * 42)

    for kappa in kappas:
        L_br, Sg = build_system('bridge', gamma, J, kappa=kappa,
                                bridge_model=model)
        err, n_p, _ = palindrome_err(np.linalg.eigvals(L_br), Sg)
        log(f"{kappa:>10.5f}  {n_p:>4}/{d2}  {err:>10.2e}  {Sg:>8.4f}")

    log()


# ============================================================
# TEST 4: WHICH VALUES MOVE
# ============================================================
def run_test_4(gamma=0.05, J=1.0, kappa=0.02):
    log("=" * 70)
    log("TEST 4: WHICH VALUES MOVE WHEN THE BRIDGE OPENS")
    log("=" * 70)
    log()

    model = 'zz_jump'
    evals_iso = np.linalg.eigvals(build_system('isolated', gamma, J)[0])
    evals_br = np.linalg.eigvals(build_system('bridge', gamma, J, kappa=kappa,
                                              bridge_model=model)[0])

    # Distance from each bridge eigenvalue to the nearest isolated one
    shifts = np.abs(evals_br[:, None] - evals_iso[None, :]).min(axis=1) / kappa

    log(f"Bridge model: {model}, kappa = {kappa}, gamma = {gamma}")
    log("Distance from each eigenvalue to the nearest one of the two pairs alone.")
    log("kappa stays well below gamma here: at kappa = gamma the values that moved")
    log("by 2 kappa land on old ones and would pass for unmoved.")
    log()
    for step in (0, 1, 2):
        n = int(np.sum(np.abs(shifts - step) < 0.01))
        log(f"  {'in place' if step == 0 else f'moved by {step} kappa':>16}: "
            f"{n:>3}/{d2}")
    log(f"Farthest from a whole step: {np.max(np.abs(shifts - np.rint(shifts))):.1e} kappa")
    log()


# ============================================================
# TEST 5: DOES THE BRIDGE HAVE A PI?
# ============================================================
def run_test_5(gamma=0.05, J=1.0, kappa=0.05):
    log("=" * 70)
    log("TEST 5: DOES THE BRIDGE HAVE A Pi?")
    log("=" * 70)
    log()

    model = 'zz_jump'
    L_iso, Sg_iso = build_system('isolated', gamma, J)
    L_br, Sg_br = build_system('bridge', gamma, J, kappa=kappa,
                               bridge_model=model)
    log(f"Bridge model: {model}, kappa = {kappa}")
    log()

    def conjugation_error(Pi, L, Sg):
        """Largest entry of Pi L Pi^-1 + L + 2 Sg, relative to L."""
        E = Pi @ L @ np.linalg.inv(Pi) + L + 2 * Sg * np.eye(d2)
        return np.max(np.abs(E)) / max(np.max(np.abs(L)), 1)

    # Build Pi operators in Pauli basis (superoperator on vectorized d^2)
    all_idx = list(iprod(range(4), repeat=N))
    num = 4 ** N  # 256

    # Build Pauli basis matrices
    pmats = []
    for idx in all_idx:
        m = PAULIS[idx[0]]
        for k in range(1, N):
            m = np.kron(m, PAULIS[idx[k]])
        pmats.append(m)

    # Pi_chain: per-site I<->X, Y->iZ, Z->iY
    PI_PERM = {0: 1, 1: 0, 2: 3, 3: 2}
    PI_SIGN = {0: 1, 1: 1, 2: 1j, 3: 1j}

    def build_Pi_pauli(all_idx):
        n = len(all_idx)
        Pi = np.zeros((n, n), dtype=complex)
        idx_map = {idx: i for i, idx in enumerate(all_idx)}
        for b, idx_b in enumerate(all_idx):
            mapped = tuple(PI_PERM[i] for i in idx_b)
            sign = 1
            for i in idx_b:
                sign *= PI_SIGN[i]
            a = idx_map[mapped]
            Pi[a, b] = sign
        return Pi

    Pi_pauli = build_Pi_pauli(all_idx)

    # Convert Pi from Pauli basis to computational vectorized basis
    # V: change-of-basis matrix from Pauli to computational
    V = np.zeros((d2, num), dtype=complex)
    for a in range(num):
        V[:, a] = pmats[a].flatten()
    V_inv = np.linalg.inv(V)

    Pi_comp = V @ Pi_pauli @ V_inv

    log("--- Check Pi_chain conjugation: Pi L Pi^-1 + L + 2 Sg = 0? ---")
    log()

    log(f"No bridge, Sg = {Sg_iso:.4f}: error "
        f"{conjugation_error(Pi_comp, L_iso, Sg_iso):.2e}")
    err = conjugation_error(Pi_comp, L_br, Sg_br)
    log(f"With the bridge, Sg = {Sg_br:.4f}: error {err:.2e}")

    if err < 1e-8:
        log("Pi_chain WORKS for this bridge.")
    else:
        log("Pi_chain does NOT work for this bridge.")
    log()

    # Check Pi^2 = X^N parity
    Pi2_comp = Pi_comp @ Pi_comp
    # X^N parity in computational vectorized basis
    XN = sx.copy()
    for k in range(1, N):
        XN = np.kron(XN, sx)

    # X^N conjugation as superoperator: rho -> X^N rho X^N
    XN_super = np.kron(XN, XN.conj())
    comm_Pi2_XN = np.max(np.abs(Pi2_comp - XN_super))
    log(f"||Pi^2 - X^N conjugation|| = {comm_Pi2_XN:.2e}")

    # Check [X^N, L_bridge] = 0
    comm_XN_L = np.max(np.abs(XN_super @ L_br - L_br @ XN_super))
    log(f"[X^N, L_bridge] = {comm_XN_L:.2e}")

    if comm_XN_L < 1e-10:
        log("X^N parity is CONSERVED by the bridge.")
    else:
        log("X^N parity is BROKEN by the bridge.")
    log()

    # Check Pi_A tensor Pi_B
    # Pi_A acts on qubits 0,1; Pi_B on qubits 2,3
    all_idx_2 = list(iprod(range(4), repeat=2))
    Pi_2 = np.zeros((16, 16), dtype=complex)
    idx_map_2 = {idx: i for i, idx in enumerate(all_idx_2)}
    for b, idx_b in enumerate(all_idx_2):
        mapped = tuple(PI_PERM[i] for i in idx_b)
        sign = 1
        for i in idx_b:
            sign *= PI_SIGN[i]
        a = idx_map_2[mapped]
        Pi_2[a, b] = sign

    # Pi_A x Pi_B in the 4-qubit Pauli basis
    Pi_AB = np.kron(Pi_2, Pi_2)  # 256 x 256 in Pauli basis
    Pi_AB_comp = V @ Pi_AB @ V_inv

    # Pi acts site by site, so Pi_A x Pi_B is Pi_chain
    log(f"||Pi_A x Pi_B - Pi_chain|| = "
        f"{np.max(np.abs(Pi_AB_comp - Pi_comp)):.2e}")
    log()

    # The spectrum itself: could any other Pi do it?
    err_ev, np_ev, _ = palindrome_err(np.linalg.eigvals(L_br), Sg_br)
    log(f"Eigenvalue pairing at Sg={Sg_br:.4f}: "
        f"{np_ev}/{d2}, err = {err_ev:.2e}")
    if np_ev < d2:
        log("The spectrum does not pair, so no other Pi can do it either.")

    log()


# ============================================================
# MAIN
# ============================================================
if __name__ == "__main__":
    t0 = time.time()
    log("N=4 Across the Boundary: Two N=2 Systems Meeting")
    log(f"Started: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"N={N}, d={d}, d^2={d2}")
    log()

    t1 = time.time()
    results_1 = run_test_1()
    log(f"[Test 1 completed in {time.time() - t1:.1f}s]")
    log()

    t3 = time.time()
    run_test_3()
    log(f"[Test 3 completed in {time.time() - t3:.1f}s]")
    log()

    t2 = time.time()
    run_test_2()
    log(f"[Test 2 completed in {time.time() - t2:.1f}s]")
    log()

    t4 = time.time()
    run_test_4()
    log(f"[Test 4 completed in {time.time() - t4:.1f}s]")
    log()

    t5 = time.time()
    run_test_5()
    log(f"[Test 5 completed in {time.time() - t5:.1f}s]")
    log()

    # ============================================================
    # OVERALL SUMMARY
    # ============================================================
    log("=" * 70)
    log("OVERALL SUMMARY")
    log("=" * 70)
    log()
    log("Test 1: Three spectral architectures compared")
    log("  Chain, isolated pairs, and bridge with multiple coupling models.")
    log()
    log("Test 3: Equal, unequal and one-way kappa")
    log("  Whether the two directions have to be equally strong.")
    log()
    log("Test 2: Kappa sweep")
    log("  How the pairs part as the bridge opens.")
    log()
    log("Test 4: Which values move")
    log("  Where the bridge puts values that the two pairs alone do not have.")
    log()
    log("Test 5: Pi operator")
    log("  Whether Pi_chain conjugates the bridge Liouvillian.")
    log()

    log(f"Total runtime: {time.time() - t0:.1f}s")
    log(f"Results: {OUT_PATH}")
    _outf.close()
