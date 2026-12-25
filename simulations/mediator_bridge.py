#!/usr/bin/env python3
"""
The Mediator Bridge: S Was Always There
=======================================
Test 1: Palindrome survives (theorem says yes, verify)
Test 2: Cross-pair information flow (the central question), every start once more
        with the bridge cut
Test 3: The two bonds of the mediator, its noise, the same noise on every site, and
        each site held
Test 4: Standing wave across the bridge (correlators)
Test 5: Decoder: the five rates in the spectrum and in the state
Test 6: Robustness against direct leakage

Topology:  1 -- 2 -- M -- 4 -- 5
          [Pair A]   ^   [Pair B]
                   bridge

The palindrome pairs the eigenvalues of L about one point -Sg. If they pair,
their mean is that point, and their mean is trace(L)/dim. So there is one
centre to score at, Sg = -trace(L)/dim, and nothing to search for.

Script: simulations/mediator_bridge.py
Output: simulations/results/mediator_bridge.txt
"""

import numpy as np
from itertools import product as iprod
from scipy.linalg import expm, expm_frechet
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
import os, sys, time

# ============================================================
# OUTPUT
# ============================================================
OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "results", "mediator_bridge.txt")
# Opened lazily on first log(): a bare `import mediator_bridge` (the module
# doubles as the N=5 primitive library) must not truncate the tracked
# results file. It did, for months, at module scope with mode "w".
_outf = None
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
# INFRASTRUCTURE (N=5)
# ============================================================
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, sx, sy, sz]
PNAMES = ['I', 'X', 'Y', 'Z']
up = np.array([1, 0], dtype=complex)
dn = np.array([0, 1], dtype=complex)
plus = (up + dn) / np.sqrt(2)

N = 5
d = 2 ** N   # 32
d2 = d * d   # 1024


def site_op(op, k, nq=N):
    ops = [I2] * nq; ops[k] = op
    r = ops[0]
    for o in ops[1:]: r = np.kron(r, o)
    return r


def build_H_heisenberg(bonds, Js, nq=N):
    """Heisenberg Hamiltonian. bonds: list of (i,j), Js: list of coupling strengths."""
    dim = 2 ** nq
    H = np.zeros((dim, dim), dtype=complex)
    for (i, j), J in zip(bonds, Js):
        for P in [sx, sy, sz]:
            H += J * site_op(P, i, nq) @ site_op(P, j, nq)
    return H


def build_L_H(H, nq=N):
    dim = 2 ** nq
    Id = np.eye(dim)
    return -1j * (np.kron(H, Id) - np.kron(Id, H.T))


def build_L_D_zdeph(gammas, nq=N):
    dim = 2 ** nq
    dim2 = dim * dim
    L_D = np.zeros((dim2, dim2), dtype=complex)
    for k in range(nq):
        Zk = site_op(sz, k, nq)
        L_D += gammas[k] * (np.kron(Zk, Zk.conj()) - np.eye(dim2))
    return L_D


def add_lindblad_jump(L, F, kappa, nq=N):
    dim = 2 ** nq
    Id = np.eye(dim)
    FdF = F.conj().T @ F
    L += kappa * (np.kron(F, F.conj())
                  - 0.5 * np.kron(FdF, Id)
                  - 0.5 * np.kron(Id, FdF.T))
    return L


def centre(L):
    """Sg of the one point -Sg the spectrum of L can pair about: -trace(L)/dim."""
    return -np.trace(L).real / len(L)


def palindrome_err(evals, Sg, tol=1e-12):
    """Hold the spectrum against its mirror image -(lambda + 2 Sg).

    Returns the largest distance from an eigenvalue to the nearest mirror image,
    how many eigenvalues find an image with each image used once, and the total. If
    the spectrum pairs, all of them do. An image counts within tol of the largest
    |eigenvalue|: the solver's error goes with that, 1e-14 to 2e-14 of it on this
    chain for bonds from 0.01 to 10000.
    """
    miss = np.abs(evals[:, None] + evals[None, :] + 2 * Sg)
    partner = maximum_bipartite_matching(csr_matrix(miss < tol * np.abs(evals).max()),
                                         perm_type='column')
    return np.max(np.min(miss, axis=1)), int(np.sum(partner >= 0)), len(evals)


def cubes(L):
    """Sum of (lambda + Sg)^3 over the spectrum: zero if it pairs about -Sg.

    With whole numbers for the bonds and rates every step is a whole number, exact.
    """
    A = L + centre(L) * np.eye(len(L))
    return np.sum((A @ A) * A.T).real


def in_the_end(rho):
    """What the bonds and the dephasing leave of a start when any site other than M is
    dephased: how many spins are up, and every arrangement with the same number up
    equally likely. No rate is in it."""
    ups = np.array([bin(k).count("1") for k in range(len(rho))])
    p = np.real(np.diag(rho)); out = np.zeros(len(rho))
    for k in range(ups.max() + 1):
        out[ups == k] = p[ups == k].mean()
    return np.diag(out).astype(complex)


# ============================================================
# PARTIAL TRACE & QUANTUM METRICS
# ============================================================
def ptrace_keep(rho_full, nq, keep):
    """Partial trace keeping qubits in 'keep' list. General N-qubit."""
    traced = [k for k in range(nq) if k not in keep]
    order = list(keep) + traced
    dk, dt = 2 ** len(keep), 2 ** len(traced)
    r = rho_full.reshape([2] * (2 * nq))
    r = r.transpose(order + [nq + k for k in order]).reshape(dk, dt, dk, dt)
    return np.trace(r, axis1=1, axis2=3)


def purity(rho):
    return np.real(np.trace(rho @ rho))


def l1_coherence(rho):
    return np.sum(np.abs(rho)) - np.sum(np.abs(np.diag(rho)))


def psi_norm(rho):
    dd = rho.shape[0]
    if dd <= 1: return 0.0
    return l1_coherence(rho) / (dd - 1)


def compute_CPsi(rho):
    """CΨ = purity * normalized L1 coherence."""
    C = purity(rho)
    Psi = psi_norm(rho)
    return C * Psi, C, Psi


def concurrence_2q(rho):
    """Wootters concurrence for 2-qubit density matrix."""
    sy2 = np.kron(sy, sy)
    rho_tilde = sy2 @ rho.conj() @ sy2
    R = rho @ rho_tilde
    ev = np.sort(np.real(np.sqrt(np.maximum(np.linalg.eigvals(R), 0))))[::-1]
    return max(0, ev[0] - ev[1] - ev[2] - ev[3])


def von_neumann(rho):
    evals = np.linalg.eigvalsh(rho)
    evals = evals[evals > 1e-15]
    return -np.sum(evals * np.log2(evals))


def mutual_info(rho_full, nq, keep_A, keep_B):
    """I(A:B) = S(A) + S(B) - S(AB)."""
    keep_AB = sorted(set(keep_A) | set(keep_B))
    rho_A = ptrace_keep(rho_full, nq, keep_A)
    rho_B = ptrace_keep(rho_full, nq, keep_B)
    rho_AB = ptrace_keep(rho_full, nq, keep_AB)
    rho_A = (rho_A + rho_A.conj().T) / 2
    rho_B = (rho_B + rho_B.conj().T) / 2
    rho_AB = (rho_AB + rho_AB.conj().T) / 2
    return von_neumann(rho_A) + von_neumann(rho_B) - von_neumann(rho_AB)


# ============================================================
# SYSTEM CONSTRUCTION
# ============================================================
def build_mediator_system(J_A=1.0, J_AM=1.0, J_MB=1.0, J_B=1.0,
                          gammas=None):
    """Build 5-qubit mediator bridge: 0-1-2-3-4.
    Pair A: 0,1. Mediator: 2. Pair B: 3,4.
    """
    if gammas is None:
        gammas = [0.05] * N

    bonds = [(0, 1), (1, 2), (2, 3), (3, 4)]
    Js = [J_A, J_AM, J_MB, J_B]

    H = build_H_heisenberg(bonds, Js)
    L = build_L_H(H) + build_L_D_zdeph(gammas)
    Sg = sum(gammas)
    return L, Sg, H


def make_initial_state(name='bell_A_0M_pp_B'):
    """Build initial state for 5-qubit system."""
    if name == 'bell_A_0M_pp_B':
        # Bell(0,1) x |0>_2 x |+>_3 x |+>_4
        psi_A = (np.kron(up, up) + np.kron(dn, dn)) / np.sqrt(2)
        psi = np.kron(np.kron(psi_A, up), np.kron(plus, plus))
    elif name == 'bell_A_0M_bell_B':
        psi_A = (np.kron(up, up) + np.kron(dn, dn)) / np.sqrt(2)
        psi_B = (np.kron(up, up) + np.kron(dn, dn)) / np.sqrt(2)
        psi = np.kron(np.kron(psi_A, up), psi_B)
    elif name == '00000':
        psi = np.zeros(d, dtype=complex); psi[0] = 1
    elif name == '01010':
        idx = 0b01010
        psi = np.zeros(d, dtype=complex); psi[idx] = 1
    elif name == 'W5':
        psi = np.zeros(d, dtype=complex)
        for k in range(N):
            idx = 1 << (N - 1 - k)
            psi[idx] = 1 / np.sqrt(N)
    elif name == 'GHZ5':
        psi = np.zeros(d, dtype=complex)
        psi[0] = 1 / np.sqrt(2)
        psi[d - 1] = 1 / np.sqrt(2)
    else:
        raise ValueError(f"Unknown state: {name}")
    return np.outer(psi, psi.conj())


def evolve_rho(L, rho0, t):
    """Evolve density matrix to time t (or, with L already exp(L dt), one step: t = None)."""
    rho0_vec = rho0.flatten()
    rho_t_vec = (L if t is None else expm(L * t)) @ rho0_vec
    rho_t = rho_t_vec.reshape(d, d)
    return (rho_t + rho_t.conj().T) / 2


# ============================================================
# PAULI BASIS (for Pi operator)
# ============================================================
all_idx = list(iprod(range(4), repeat=N))
num = 4 ** N  # 1024

PI_PERM = {0: 1, 1: 0, 2: 3, 3: 2}
PI_SIGN = {0: 1, 1: 1, 2: 1j, 3: 1j}


def build_Pi_pauli(idx_list, nq=N):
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


def xy_weight(idx):
    return sum(1 for i in idx if i in (1, 2))


# ============================================================
# TEST 1: PALINDROME SURVIVES
# ============================================================
def run_test_1(J_A=1.0, J_AM=1.0, J_MB=1.0, J_B=1.0, gamma=0.05):
    log("=" * 70)
    log("TEST 1: DOES THE PALINDROME SURVIVE?")
    log("=" * 70)
    log()

    gammas = [gamma] * N
    L, Sg, H = build_mediator_system(J_A, J_AM, J_MB, J_B, gammas)

    log(f"N={N}, d={d}, d^2={d2}")
    log(f"J_A={J_A}, J_AM={J_AM}, J_MB={J_MB}, J_B={J_B}")
    log(f"gamma={gamma} (uniform), Sg={Sg:.4f}")
    log(f"Topology: 0 -- 1 -- M(2) -- 3 -- 4")
    log()

    t_eig = time.time()
    evals = np.linalg.eigvals(L)
    log(f"Eigendecomposition: {time.time() - t_eig:.1f}s")

    # Palindrome check
    b_err, b_np, _ = palindrome_err(evals, centre(L))
    log()
    log(f"Palindromic pairs: {b_np}/{d2}")
    log(f"Pairing error: {b_err:.2e}")
    log(f"Centre: Sg = -trace(L)/dim = {centre(L):.6f} (sum of the rates {Sg:.6f})")
    log()

    if b_np == d2:
        log("PALINDROME CONFIRMED. All 1024 eigenvalues paired.")
    else:
        log(f"WARNING: Only {b_np}/{d2} pairs found!")
    log()

    # All spins flipped at once
    XN = sx.copy()
    for k in range(1, N): XN = np.kron(XN, sx)
    XN_super = np.kron(XN, XN.conj())
    comm_xn = np.max(np.abs(XN_super @ L - L @ XN_super))
    log(f"[X^{N}, L] = {comm_xn:.2e}")
    log(f"All {N} spins flipped at once: L {'stays as it is' if comm_xn == 0.0 else 'changes'}")
    log()

    # Pi operator check
    log("--- Pi operator conjugation ---")
    Pi_pauli = build_Pi_pauli(all_idx)

    # Build Pauli basis matrices
    pmats = []
    for idx in all_idx:
        m = PAULIS[idx[0]]
        for k in range(1, N):
            m = np.kron(m, PAULIS[idx[k]])
        pmats.append(m)

    V = np.zeros((d2, num), dtype=complex)
    for a in range(num):
        V[:, a] = pmats[a].flatten()
    V_inv = np.linalg.inv(V)

    Pi_comp = V @ Pi_pauli @ V_inv
    Pi_inv = np.linalg.inv(Pi_comp)

    L_norm = max(np.max(np.abs(L)), 1)
    E = Pi_comp @ L @ Pi_inv + L + 2 * Sg * np.eye(d2)
    pi_err = np.max(np.abs(E)) / L_norm

    log(f"Pi conjugation error: {pi_err:.2e} (Sg={Sg:.6f})")
    if pi_err == 0.0:
        log("Pi WORKS for the mediator bridge.")
    else:
        log("Pi does NOT work.")
    log()

    # Spectral statistics
    rates = -evals.real
    n_ss = int(np.sum(np.abs(rates) < 1e-8))
    # two rates of this chain are 7e-7 apart; equal ones differ by rounding, 1e-13
    unique_rates = 1 + int(np.sum(np.diff(np.sort(rates)) > 1e-10))
    log(f"Steady states: {n_ss}")
    log(f"Distinct rates: {unique_rates}")
    log(f"Rate range: [{np.min(rates):.6f}, {np.max(rates):.6f}]")
    log()

    # Compare with N=4 chain and isolated pairs
    log("--- Comparison systems ---")
    log()

    # N=4 chain (no mediator)
    bonds4 = [(0, 1), (1, 2), (2, 3)]
    H4 = build_H_heisenberg(bonds4, [J_A, J_AM, J_MB], nq=4)
    d4 = 16; d4_2 = 256
    L4 = build_L_H(H4, 4) + build_L_D_zdeph([gamma] * 4, 4)
    evals4 = np.linalg.eigvals(L4)
    b4_err, b4_np, _ = palindrome_err(evals4, centre(L4))
    log(f"N=4 chain (0-1-2-3): {b4_np}/{d4_2} palindromic, err={b4_err:.2e}")

    # Isolated pairs
    bonds_iso = [(0, 1), (2, 3)]
    H_iso = build_H_heisenberg(bonds_iso, [J_A, J_B], nq=4)
    L_iso = build_L_H(H_iso, 4) + build_L_D_zdeph([gamma] * 4, 4)
    evals_iso = np.linalg.eigvals(L_iso)
    bi_err, bi_np, _ = palindrome_err(evals_iso, centre(L_iso))
    log(f"Isolated pairs (0-1, 2-3): {bi_np}/{d4_2} palindromic, err={bi_err:.2e}")
    log()

    return L, Sg, H, evals, Pi_comp, V, V_inv


# ============================================================
# TEST 2: CROSS-PAIR INFORMATION FLOW
# ============================================================
PAIRS = {'15': [0, 4], '24': [1, 3], '14': [0, 3], '25': [1, 4]}


def follow(step, rho0, n_steps):
    """CPsi and concurrence of the four cross pairs and MI(A:B), step by step."""
    cpsi = {p: [] for p in PAIRS}; conc = {p: [] for p in PAIRS}; mi_ab = []
    rho_t = rho0.copy()
    for k in range(n_steps):
        if k:
            rho_t = evolve_rho(step, rho_t, None)
        for p, keep in PAIRS.items():
            rho_p = ptrace_keep(rho_t, N, keep)
            cpsi[p].append(compute_CPsi(rho_p)[0])
            conc[p].append(concurrence_2q(rho_p))
        mi_ab.append(mutual_info(rho_t, N, [0, 1], [3, 4]))
    return ({p: np.array(v) for p, v in cpsi.items()},
            {p: np.array(v) for p, v in conc.items()}, np.array(mi_ab))


def run_test_2(L, Sg, H):
    log("=" * 70)
    log("TEST 2: CROSS-PAIR INFORMATION FLOW")
    log("=" * 70)
    log()

    t_points = np.linspace(0, 30, 3001); step = expm(L * t_points[1])
    step_cut = expm(build_mediator_system(J_MB=0.0)[0] * t_points[1])

    initial_states = {
        'Bell_A|0>M|++>B': 'bell_A_0M_pp_B',
        'Bell_A|0>M|Bell>B': 'bell_A_0M_bell_B',
        '|00000>': '00000',
        '|01010>': '01010',
        'W5': 'W5',
        'GHZ5': 'GHZ5',
    }

    # Pair A = qubits 0,1. Pair B = qubits 3,4. M = qubit 2.
    log("Metrics: CPsi and concurrence of the four pairs across, and MI(A:B). The")
    log("pair labels count the sites 1 2 M 4 5: 15 is edge-edge (qubits 0 and 4), 24")
    log("boundary-boundary (1 and 3), 14 is 0 and 3, 25 is 1 and 4.")
    log("Cut: the same start with the bond M-3 taken out. No term of the generator joins")
    log("the two sides then, so what a reading shows there has not crossed.")
    log()

    def top(v):
        return f"{np.max(v):.6f}" + (f" at t = {t_points[np.argmax(v)]:.2f}"
                                     if np.max(v) > 1e-6 else "")

    for sname, skey in initial_states.items():
        log(f"--- Initial state: {sname} ---")
        log()

        rho0 = make_initial_state(skey)
        cpsi, conc, mi_ab = follow(step, rho0, len(t_points))
        cpsi_c, conc_c, mi_c = follow(step_cut, rho0, len(t_points))

        # Summary
        for p in PAIRS:
            log(f"  CPsi_{p} max: {top(cpsi[p]):<21} "
                f"{'(> 1/4!)' if np.any(cpsi[p] > 0.25) else '(< 1/4) '}  "
                f"cut: {top(cpsi_c[p])}")
        for p in PAIRS:
            log(f"  Conc_{p} max: {top(conc[p]):<30}  cut: {top(conc_c[p])}")
        log(f"  MI(A:B) max: {top(mi_ab):<30}  cut: {top(mi_c)}")

        for p in PAIRS:
            if np.any(cpsi[p] > 0.25):
                over = np.flatnonzero(cpsi[p] > 0.25)
                log(f"  CPsi_{p} above 1/4 from t = {t_points[over[0]]:.2f} to "
                    f"{t_points[over[-1]]:.2f}; concurrence at its peak "
                    f"{conc[p][np.argmax(cpsi[p])]:.6f}")

        # Time series at key points
        log()
        log(f"  {'t':>6}  {'CPsi15':>8}  {'CPsi24':>8}  {'C15':>8}  "
            f"{'C24':>8}  {'MI':>8}")
        log(f"  {'-'*54}")
        for idx in range(0, 3000, 300):
            log(f"  {t_points[idx]:>6.1f}  {cpsi['15'][idx]:>8.4f}  "
                f"{cpsi['24'][idx]:>8.4f}  {conc['15'][idx]:>8.4f}  "
                f"{conc['24'][idx]:>8.4f}  {mi_ab[idx]:>8.4f}")
        log()

    # QST Fidelity
    log("--- QST Fidelity: qubit 0 -> qubit 4 ---")
    log()

    mub_states = [up, dn, plus, (up - dn) / np.sqrt(2),
                  (up + 1j * dn) / np.sqrt(2), (up - 1j * dn) / np.sqrt(2)]
    mub_names = ['|0>', '|1>', '|+>', '|->', '|+i>', '|-i>']

    log(f"  {'Input':>6}  {'t_max_F':>8}  {'max_F':>8}  {'F(t=1)':>8}  "
        f"{'F(t=5)':>8}")
    log(f"  {'-'*42}")

    best_avg_F = 0; best_t = 0
    fid_vs_t = np.zeros(len(t_points))

    for mi, psi_in in enumerate(mub_states):
        # Prepare: psi_in on qubit 0, rest |0>
        psi_full = psi_in.copy()
        for k in range(1, N):
            psi_full = np.kron(psi_full, up)
        rho0 = np.outer(psi_full, psi_full.conj())

        fids = []
        for t in t_points:
            if t == 0:
                rho_t = rho0.copy()
            else:
                rho_t = evolve_rho(step, rho_t, None)
            rho_5 = ptrace_keep(rho_t, N, [4])  # qubit 4 (far end)
            F = np.real(psi_in.conj() @ rho_5 @ psi_in)
            fids.append(F)

        fids = np.array(fids)
        fid_vs_t += fids
        t_max = t_points[np.argmax(fids)]
        F_max = np.max(fids)
        F_1 = fids[np.argmin(np.abs(t_points - 1))]
        F_5 = fids[np.argmin(np.abs(t_points - 5))]

        log(f"  {mub_names[mi]:>6}  {t_max:>8.2f}  {F_max:>8.4f}  "
            f"{F_1:>8.4f}  {F_5:>8.4f}")

    fid_vs_t /= len(mub_states)
    t_best = t_points[np.argmax(fid_vs_t)]
    F_best = np.max(fid_vs_t)
    log()
    log(f"  Average QST fidelity: {F_best:.4f} at t = {t_best:.2f}")
    log(f"  (0.5 if nothing arrives; 2/3 is the most that measuring the qubit and")
    log(f"  sending on the outcome can give)")
    log()


# ============================================================
# TEST 3: THE BONDS OF THE MEDIATOR AND THE NOISE, SITE BY SITE
# ============================================================
def run_test_3(gamma=0.05):
    log("=" * 70)
    log("TEST 3: THE BONDS OF THE MEDIATOR AND THE NOISE, SITE BY SITE")
    log("=" * 70)
    log()
    log("(a) and (b): initial state Bell_A|0>M|++>B, read at t = 5.")
    log()

    rho0 = make_initial_state('bell_A_0M_pp_B')
    t_measure = 5.0

    # (a) Coupling asymmetry: sweep J_AM and J_MB
    log("--- (a) Coupling asymmetry: J_AM vs J_MB ---")
    log()
    log(f"  {'J_AM':>6}  {'J_MB':>6}  {'CPsi15':>8}  {'CPsi24':>8}  "
        f"{'Conc15':>8}  {'MI':>8}")
    log(f"  {'-'*50}")

    J_range = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    for J_AM in J_range:
        for J_MB in [1.0]:  # fix J_MB, sweep J_AM
            L, Sg, H = build_mediator_system(1.0, J_AM, J_MB, 1.0,
                                              [gamma] * N)
            rho_t = evolve_rho(L, rho0, t_measure)
            rho_15 = ptrace_keep(rho_t, N, [0, 4])
            rho_24 = ptrace_keep(rho_t, N, [1, 3])
            cp15, _, _ = compute_CPsi(rho_15)
            cp24, _, _ = compute_CPsi(rho_24)
            c15 = concurrence_2q(rho_15)
            mi = mutual_info(rho_t, N, [0, 1], [3, 4])
            log(f"  {J_AM:>6.2f}  {J_MB:>6.2f}  {cp15:>8.4f}  {cp24:>8.4f}  "
                f"{c15:>8.4f}  {mi:>8.4f}")
    log()

    # Same but sweep J_MB
    log(f"  {'J_AM':>6}  {'J_MB':>6}  {'CPsi15':>8}  {'CPsi24':>8}  "
        f"{'Conc15':>8}  {'MI':>8}")
    log(f"  {'-'*50}")
    for J_MB in J_range:
        L, Sg, H = build_mediator_system(1.0, 1.0, J_MB, 1.0,
                                          [gamma] * N)
        rho_t = evolve_rho(L, rho0, t_measure)
        rho_15 = ptrace_keep(rho_t, N, [0, 4])
        rho_24 = ptrace_keep(rho_t, N, [1, 3])
        cp15, _, _ = compute_CPsi(rho_15)
        cp24, _, _ = compute_CPsi(rho_24)
        c15 = concurrence_2q(rho_15)
        mi = mutual_info(rho_t, N, [0, 1], [3, 4])
        log(f"  {1.0:>6.2f}  {J_MB:>6.2f}  {cp15:>8.4f}  {cp24:>8.4f}  "
            f"{c15:>8.4f}  {mi:>8.4f}")
    log()

    # (b) Mediator noise sweep
    log("--- (b) Mediator noise: gamma_M sweep ---")
    log()
    log(f"  {'gM':>6}  {'CPsi15':>8}  {'CPsi24':>8}  {'Conc15':>8}  "
        f"{'MI':>8}  {'Paired':>8}")
    log(f"  {'-'*52}")

    for gM in np.linspace(0, 0.5, 15):
        gammas = [gamma, gamma, gM, gamma, gamma]
        L, Sg, H = build_mediator_system(gammas=gammas)
        evals = np.linalg.eigvals(L)
        _, b_np, _ = palindrome_err(evals, centre(L))

        rho_t = evolve_rho(L, rho0, t_measure)
        rho_15 = ptrace_keep(rho_t, N, [0, 4])
        rho_24 = ptrace_keep(rho_t, N, [1, 3])
        cp15, _, _ = compute_CPsi(rho_15)
        cp24, _, _ = compute_CPsi(rho_24)
        c15 = concurrence_2q(rho_15)
        mi = mutual_info(rho_t, N, [0, 1], [3, 4])
        log(f"  {gM:>6.3f}  {cp15:>8.4f}  {cp24:>8.4f}  {c15:>8.4f}  "
            f"{mi:>8.4f}  {b_np:>4}/{d2}")
    log()

    # (c) The same step on one site at a time
    log("--- (c) The same noise on one site at a time, not only on M ---")
    log()
    log("The rate of one site goes from 0 to 0.5, the others stay at 0.05. What that")
    log("takes of MI(A:B), in percent, at three moments and at the peak (each curve's own")
    log("largest value up to t = 5). A minus: it leaves more.")
    log()
    log(f"  {'Initial state':>18}  {'read':>10}  {'0':>6}  {'1':>6}  {'M':>6}  "
        f"{'3':>6}  {'4':>6}")
    log(f"  {'-'*69}")
    starts = {'Bell_A|0>M|++>B': 'bell_A_0M_pp_B',
              'Bell_A|0>M|Bell>B': 'bell_A_0M_bell_B', '|01010>': '01010'}
    dt = 0.01
    curves = {}; late = {}
    for site in range(N):
        for g in (0.0, 0.5):
            gammas = [gamma] * N; gammas[site] = g
            L = build_mediator_system(gammas=gammas)[0]
            step, on = expm(L * dt), expm(L * t_measure)
            for sname, skey in starts.items():
                rho_t = make_initial_state(skey); mis = []
                for k in range(int(round(t_measure / dt)) + 1):
                    if k:
                        rho_t = evolve_rho(step, rho_t, None)
                    mis.append(mutual_info(rho_t, N, [0, 1], [3, 4]))
                curves[sname, site, g] = mis
                late[sname, site, g] = mutual_info(evolve_rho(on, rho_t, None), N,
                                                   [0, 1], [3, 4])
    for sname in starts:
        for read, value in (('at t = 5', lambda k: curves[k][-1]),
                            ('at t = 0.5', lambda k: curves[k][int(round(0.5 / dt))]),
                            ('at peak', lambda k: max(curves[k])),
                            ('at t = 10', lambda k: late[k])):
            row = [100 * (1 - value((sname, site, 0.5)) / value((sname, site, 0.0)))
                   for site in range(N)]
            log(f"  {sname:>18}  {read:>10}  " + "  ".join(f"{x:>6.1f}" for x in row))
    log()
    log("In the end no rate matters, as long as any site other than M is dephased. The bonds")
    log("and the dephasing leave standing only how many spins are up, every arrangement with")
    log("that number equally likely. MI(A:B) then, and with M alone dephased (t = 20480):")
    alone = expm(build_mediator_system(gammas=[0, 0, gamma, 0, 0])[0] * 5)
    for _ in range(12):
        alone = alone @ alone
    for sname, skey in starts.items():
        rho = make_initial_state(skey)
        left = mutual_info(in_the_end(rho), N, [0, 1], [3, 4])
        only = mutual_info(evolve_rho(alone, rho, None), N, [0, 1], [3, 4])
        log(f"  {sname:>18}  {left:>7.4f}  {only:>7.4f}")
    log()

    # (d) One site held by dephasing without limit
    log("--- (d) One site held ---")
    log()
    log("A site dephased without limit is held up or down: its coherence is gone at once,")
    log("and no bond can turn it. What is left of L is its part between elements with ket")
    log("and bra equal there. MI(A:B) at t = 5, the other sites at 0.05:")
    log()
    log(f"  {'Initial state':>18}  {'0':>7}  {'1':>7}  {'M':>7}  {'3':>7}  {'4':>7}")
    log(f"  {'-'*63}")
    b = np.arange(d)
    table = {sname: [] for sname in starts}; own = {}
    for site in range(N):
        same = ((b[:, None] ^ b[None, :]) >> (N - 1 - site)) & 1 == 0
        gammas = [gamma] * N; gammas[site] = 0.0
        L = build_mediator_system(gammas=gammas)[0] * np.outer(same, same)
        step = expm(L * t_measure)
        for sname, skey in starts.items():
            rho_t = evolve_rho(step, make_initial_state(skey) * same, None)
            table[sname].append(mutual_info(rho_t, N, [0, 1], [3, 4]))
            if site == 1:
                own[sname, 1] = mutual_info(rho_t, N, [1], [3, 4])
            if site == 3:
                own[sname, 3] = mutual_info(rho_t, N, [0, 1], [3])
    for sname in starts:
        log(f"  {sname:>18}  " + "  ".join(f"{abs(x):>7.4f}" for x in table[sname]))
    log()
    first = next(iter(starts))
    log(f"From {first} the held site alone with the other pair: "
        f"MI(1:B) = {own[first, 1]:.4f}, MI(A:3) = {own[first, 3]:.4f}.")
    log()
    log("At a finite rate a site is held only for a time, the longer the higher the rate.")
    log(f"MI(A:B) from {first} with such a rate on M:")
    log()
    times = [5, 40, 320, 5120]
    log(f"  {'rate':>8}  " + "  ".join(f"{'t = ' + str(t):>8}" for t in times))
    log(f"  {'-'*48}")
    for g in (10.0, 100.0, 1000.0, 10000.0):
        gammas = [gamma] * N; gammas[2] = g
        step = expm(build_mediator_system(gammas=gammas)[0] * times[0]); t = times[0]
        row = []
        while True:
            if t in times:
                row.append(mutual_info(evolve_rho(step, rho0, None), N, [0, 1], [3, 4]))
            if t == times[-1]:
                break
            step = step @ step; t *= 2
        log(f"  {g:>8.0f}  " + "  ".join(f"{x:>8.4f}" for x in row))
    log()


# ============================================================
# TEST 4: STANDING WAVE
# ============================================================
def run_test_4(L, H, gamma=0.05):
    log("=" * 70)
    log("TEST 4: STANDING WAVE ACROSS THE BRIDGE")
    log("=" * 70)
    log()
    log("Correlators from Bell_A|0>M|++>B; pair labels as in Test 2. A standing wave needs")
    log("two equal waves running against each other, and this start does not hold them")
    log("(experiments/seats/THE_BLIND_SITE.md, section 1).")
    log()

    rho_t = make_initial_state('bell_A_0M_pp_B')
    step = expm(L * 2.0)

    # Two-point correlators
    pairs = [(0, 4), (1, 3), (0, 2), (2, 4), (0, 1), (3, 4)]
    pair_names = ['15(edge)', '24(bnd)', '1M', 'M5', '12(A)', '45(B)']

    hdr = f"  {'t':>6}"
    for pn in pair_names:
        hdr += f"  {'XX_'+pn:>10}  {'ZZ_'+pn:>10}"
    log(hdr)
    log(f"  {'-'*130}")

    for t in range(0, 21, 2):
        if t:
            rho_t = evolve_rho(step, rho_t, None)
        row = f"  {t:>6.1f}"
        for i, j in pairs:
            XX = site_op(sx, i) @ site_op(sx, j)
            xx_val = np.real(np.trace(XX @ rho_t))
            ZZ = site_op(sz, i) @ site_op(sz, j)
            zz_val = np.real(np.trace(ZZ @ rho_t))
            row += f"  {xx_val:>10.4f}  {zz_val:>10.4f}"
        log(row)
    log()


# ============================================================
# TEST 5: DECODER (what the five rates and the bond J_AM leave to be read)
# ============================================================
def run_test_5(L, Sg, gamma=0.05):
    log("=" * 70)
    log("TEST 5: DECODER ACROSS THE BRIDGE")
    log("=" * 70)
    log()

    # The spectrum: the chain read from its other end is the same chain
    log("--- The five rates in the spectrum ---")
    log()

    def spectrum(**change):
        rates = [gamma] * N
        for site, by in change.items():
            rates[int(site[1])] += by
        return np.linalg.eigvals(build_mediator_system(gammas=rates)[0])

    def apart(a, b):
        gap = np.abs(a[:, None] - b[None, :])
        return max(gap.min(axis=0).max(), gap.min(axis=1).max())

    log("The rate of one site raised by 0.01. Largest distance from an eigenvalue of")
    log("one spectrum to the nearest of the other:")
    raised = [spectrum(**{f"q{j}": 0.01}) for j in range(N)]
    far = {(i, j): apart(raised[i], raised[j])
           for i, j in [(0, 4), (1, 3), (0, 1), (0, 2), (1, 2)]}
    for (i, j), x in far.items():
        log(f"  on {'01M34'[i]} or on {'01M34'[j]}: {x:.2e}")
    profile = [0.03, 0.08, 0.05, 0.02, 0.07]
    turned = apart(*(np.linalg.eigvals(build_mediator_system(gammas=g)[0])
                     for g in (profile, profile[::-1])))
    log(f"Five different rates against the same five read from the other end: {turned:.2e}")
    if max(far[0, 4], far[1, 3], turned) < 1e-6 * min(far[0, 1], far[0, 2], far[1, 2]):
        log("The spectrum does not tell an end from the other end: raised one at a time, the")
        log("five rates give it at most three different answers.")
    else:
        log("The spectrum tells a site from its mirror image.")
    log()

    # The state: its derivative by each rate
    log("--- The five rates in the state at t=5, from Bell_A|0>M|++>B ---")
    log()
    t_read = 5.0
    rho0_vec = make_initial_state('bell_A_0M_pp_B').flatten()
    answers = [(expm_frechet(L * t_read,
                             t_read * build_L_D_zdeph(np.eye(N)[j]),
                             compute_expm=False) @ rho0_vec).reshape(d, d)
               for j in range(N)]
    for label, keep in (("whole state", list(range(N))), ("pair B alone", [3, 4])):
        sv = np.linalg.svd(np.array([ptrace_keep(a, N, keep).flatten()
                                     for a in answers]), compute_uv=False)
        log(f"  {label:>12}: singular values of the derivative by the five rates "
            + " ".join(f"{s:.4f}" for s in sv) + f", largest/smallest {sv[0] / sv[-1]:.1f}")
        log(f"  {'':>12}  independent marks: {int(np.sum(sv > 1e-6 * sv[0]))} of {N}")
    log()

    # Fisher information for J_AM sensitivity
    log("--- Fisher information for J_AM at t=5 ---")
    log()

    dJ = 1e-5
    L_ref = L
    L_pert, _, _ = build_mediator_system(J_AM=1.0 + dJ,
                                          gammas=[gamma] * N)
    t_fish = 5.0

    test_states = {
        '|00000>': '00000',
        '|01010>': '01010',
        'Bell_A|0>M|++>B': 'bell_A_0M_pp_B',
        'W5': 'W5',
        'GHZ5': 'GHZ5',
    }

    log(f"  {'State':>20}  {'F(J_AM)':>12}  {'Sensitivity':>12}")
    log(f"  {'-'*48}")

    for sname, skey in test_states.items():
        rho0 = make_initial_state(skey)
        rho0_vec = rho0.flatten()

        rho_ref = (expm(L_ref * t_fish) @ rho0_vec).reshape(d, d)
        rho_pert = (expm(L_pert * t_fish) @ rho0_vec).reshape(d, d)
        rho_ref = (rho_ref + rho_ref.conj().T) / 2
        rho_pert = (rho_pert + rho_pert.conj().T) / 2

        p0 = np.real(np.diag(rho_ref))
        pp = np.real(np.diag(rho_pert))
        dp = (pp - p0) / dJ

        fisher = 0
        for k in range(d):
            if p0[k] > 1e-12:
                fisher += dp[k] ** 2 / p0[k]

        sensitivity = np.linalg.norm(rho_pert - rho_ref) / dJ

        log(f"  {sname:>20}  {fisher:>12.4f}  {sensitivity:>12.4f}")

    log()


# ============================================================
# TEST 6: ROBUSTNESS AGAINST DIRECT LEAKAGE
# ============================================================
def run_test_6(gamma=0.05):
    log("=" * 70)
    log("TEST 6: ROBUSTNESS AGAINST DIRECT LEAKAGE")
    log("=" * 70)
    log()

    log("Adding XZ cross-dissipation between qubits 1 and 3 (boundary)")
    log("on top of the mediator bridge: the jumps X1 Z3, Y1 Z3, Z1 X3, Z1 Y3,")
    log("each at the rate epsilon.")
    log("Sg = -trace(L)/dim is the only centre.")
    log()

    jumps = [site_op(a, 1) @ site_op(b, 3)
             for a, b in ((sx, sz), (sy, sz), (sz, sx), (sz, sy))]

    def leaking(eps, J=1.0, g=gamma):
        L = build_mediator_system(J, J, J, J, [g] * N)[0]
        for F in jumps:
            L = add_lindblad_jump(L, F, eps)
        return L

    # If the spectrum pairs, the cubes of the offsets from the centre cancel. Their
    # sum is a cubic form in J, gamma and epsilon, and ten points fix such a form.
    ten = [(j, g, 3 - j - g) for j in range(4) for g in range(4 - j)]
    if all(cubes(leaking(e, j, g)) == 12288 * g * e * e for j, g, e in ten):
        log("With one J on every bond and one gamma on every site the sum of (lambda + Sg)^3")
        log("over the spectrum is 12288 gamma epsilon^2, in whole numbers. It is zero for a")
        log("spectrum that pairs, so with gamma > 0 none pairs at any epsilon > 0, however small.")
    else:
        log("The sum of (lambda + Sg)^3 is not 12288 gamma epsilon^2.")
    log()
    log("Paired: eigenvalues with a partner of their own within the solver's width. At the")
    log("smallest epsilon some misses are smaller than that. Err: the largest distance from")
    log("an eigenvalue to the nearest mirror image.")
    log("MI(A:B) and CPsi_24 from Bell_A|0>M|++>B at t = 5.")
    log()

    log(f"  {'epsilon':>10}  {'Sg':>8}  {'Paired':>9}  {'Err':>10}  {'Err/eps':>8}  "
        f"{'MI(t=5)':>8}  {'CPsi24':>8}")
    log(f"  {'-'*73}")

    rho0 = make_initial_state('bell_A_0M_pp_B')

    epsilons = np.concatenate([[0], np.logspace(-5, -1, 20)])

    for eps in epsilons:
        L = leaking(eps)
        b_err, b_np, _ = palindrome_err(np.linalg.eigvals(L), centre(L))

        rho_t = evolve_rho(L, rho0, 5.0)
        mi = mutual_info(rho_t, N, [0, 1], [3, 4])
        rho_24 = ptrace_keep(rho_t, N, [1, 3])
        cp24, _, _ = compute_CPsi(rho_24)

        per = f"{b_err / eps:>8.4f}" if eps else " " * 8
        log(f"  {eps:>10.5f}  {centre(L):>8.5f}  {b_np:>4}/{d2}  {b_err:>10.2e}  {per}  "
            f"{mi:>8.4f}  {cp24:>8.4f}")

    log()


# ============================================================
# MAIN
# ============================================================
if __name__ == "__main__":
    t0 = time.time()
    log("The Mediator Bridge: S Was Always There")
    log(f"Started: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log(f"N={N}, d={d}, d^2={d2}")
    log()

    # Test 1
    t1 = time.time()
    L, Sg, H, evals, Pi_comp, V, V_inv = run_test_1()
    log(f"[Test 1 completed in {time.time() - t1:.1f}s]")
    log()

    # Test 2
    t2 = time.time()
    run_test_2(L, Sg, H)
    log(f"[Test 2 completed in {time.time() - t2:.1f}s]")
    log()

    # Test 3
    t3 = time.time()
    run_test_3()
    log(f"[Test 3 completed in {time.time() - t3:.1f}s]")
    log()

    # Test 4
    t4 = time.time()
    run_test_4(L, H)
    log(f"[Test 4 completed in {time.time() - t4:.1f}s]")
    log()

    # Test 5
    t5 = time.time()
    run_test_5(L, Sg)
    log(f"[Test 5 completed in {time.time() - t5:.1f}s]")
    log()

    # Test 6
    t6 = time.time()
    run_test_6()
    log(f"[Test 6 completed in {time.time() - t6:.1f}s]")
    log()

    # Summary
    log("=" * 70)
    log("OVERALL SUMMARY")
    log("=" * 70)
    log()
    log("Test 1: Palindrome verification (theorem check)")
    log("Test 2: Cross-pair information flow (CPsi, concurrence, MI, QST)")
    log("Test 3: The two bonds of the mediator, its noise, the same noise on every site,")
    log("        and each site held")
    log("Test 4: Correlators across the bridge")
    log("Test 5: Decoder (the five rates in the spectrum and in the state, J_AM)")
    log("Test 6: Direct leakage beside the bridge")
    log()
    log(f"Total runtime: {time.time() - t0:.1f}s")
    log("Results: simulations/results/mediator_bridge.txt")
    _outf.close()
