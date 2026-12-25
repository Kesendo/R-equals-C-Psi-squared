#!/usr/bin/env python3
"""
Reading the 30%: Decoding the Noise as Information
====================================================
Test 1: Steady state signatures (no gamma profile is encoded there)
Test 3: Palindromic decoder (do the amplitudes of the modes read the rates?
        Taken block by block nearly every mode stands alone and does, for small
        changes; an eigensolver not told the blocks mixes modes that share an
        eigenvalue, and those do not; observables do, see channel_capacity.py)
Test 4: Optimal receiver state
Test 2: Transient signatures (distances of the states over time, antenna components at t = 10)
Test 5: Real IBM hardware T2* as signal

Script: simulations/reading_the_30_percent.py
Output: simulations/results/reading_the_30_percent.txt
"""

import numpy as np
from itertools import product as iprod
from scipy.linalg import expm
import os, sys, time

# ============================================================
# OUTPUT
# ============================================================
OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "results", "reading_the_30_percent.txt")
_outf = open(OUT_PATH, "w", encoding="utf-8", buffering=1)
if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

def log(msg=""):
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
PNAMES = ['I', 'X', 'Y', 'Z']


def site_op(op, k, N):
    ops = [I2] * N; ops[k] = op
    r = ops[0]
    for o in ops[1:]: r = np.kron(r, o)
    return r


def build_H_heisenberg(N, bonds, J=1.0):
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for i, j in bonds:
        for P in [sx, sy, sz]:
            H += J * site_op(P, i, N) @ site_op(P, j, N)
    return H


def build_L(H, gammas, N):
    """Lindbladian in computational (vectorized) basis, Z-dephasing."""
    d = 2 ** N; Id = np.eye(d)
    L = -1j * (np.kron(H, Id) - np.kron(Id, H.T))
    for k in range(N):
        Zk = site_op(sz, k, N)
        L += gammas[k] * (np.kron(Zk, Zk.conj()) - np.eye(d * d))
    return L


def build_pauli_basis(N):
    all_idx = list(iprod(range(4), repeat=N))
    d = 2 ** N
    pmats = []
    for idx in all_idx:
        m = PAULIS[idx[0]]
        for k in range(1, N):
            m = np.kron(m, PAULIS[idx[k]])
        pmats.append(m)
    return all_idx, pmats, d


def pauli_name(idx):
    return ''.join(PNAMES[k] for k in idx)


def xy_weight(idx):
    return sum(1 for i in idx if i in (1, 2))


def partial_trace(rho, N, sites_to_trace):
    d = 2 ** N; n_keep = N - len(sites_to_trace)
    d_keep = 2 ** n_keep
    keep_sites = [s for s in range(N) if s not in sites_to_trace]
    rho_red = np.zeros((d_keep, d_keep), dtype=complex)
    for i in range(d):
        for j in range(d):
            match = True
            for s in sites_to_trace:
                if ((i >> (N-1-s)) & 1) != ((j >> (N-1-s)) & 1):
                    match = False; break
            if not match: continue
            ri = rj = 0
            for ki, s in enumerate(keep_sites):
                ri += ((i >> (N-1-s)) & 1) << (n_keep-1-ki)
                rj += ((j >> (N-1-s)) & 1) << (n_keep-1-ki)
            rho_red[ri, rj] += rho[i, j]
    return rho_red


def von_neumann(rho):
    ev = np.linalg.eigvalsh(rho)
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log2(ev + 1e-30)))


def palindrome_err(evals, Sg, tol=1e-6):
    n = len(evals); max_err = 0; n_paired = 0
    for k in range(n):
        target = -(evals[k] + 2 * Sg)
        best = np.min(np.abs(evals - target))
        if best < tol: n_paired += 1
        if best > max_err: max_err = best
    return max_err, n_paired, n


# ============================================================
# GAMMA PROFILES
# ============================================================
def make_profiles_N3():
    profiles = {
        'uniform':    [0.05, 0.05, 0.05],
        'gradient':   [0.02, 0.05, 0.08],
        'rev_grad':   [0.08, 0.05, 0.02],
        'one_hot':    [0.001, 0.001, 0.1],
        'center_hot': [0.01, 0.1, 0.01],
        'edges_hot':  [0.1, 0.01, 0.1],
    }
    # Random profiles
    np.random.seed(42)
    for i in range(6):
        g = np.random.uniform(0.01, 0.1, 3)
        profiles[f'random_{i}'] = list(np.round(g, 4))
    # Extreme contrasts
    for i, ratio in enumerate([10, 50, 100]):
        g = [0.05, 0.05 / ratio, 0.05]
        profiles[f'extreme_{i}'] = [round(x, 5) for x in g]
    return profiles


# ============================================================
# TEST 1: STEADY STATE SIGNATURES
# ============================================================
def run_test_1(N=3):
    """With dephasing on every site of a connected Heisenberg chain the steady
    states are the mixtures of the N + 1 magnetisation-sector projectors P_m,
    whatever the rates. Checked for every profile, from both sides: L has
    N + 1 zero eigenvalues, and every P_m is one of its steady states."""
    log("=" * 70)
    log(f"TEST 1: STEADY STATE SIGNATURES (N={N})")
    log("=" * 70)
    log()

    H = build_H_heisenberg(N, [(i, i+1) for i in range(N-1)])
    ones = np.array([bin(x).count('1') for x in range(2 ** N)])
    projectors = [np.diag((ones == m).astype(complex)).flatten() for m in range(N + 1)]
    log(f"{'Profile':>12}  {'rates':>26}  {'zero eigenvalues':>16}  {'largest ||L P_m||':>17}")
    log("-" * 77)
    for name, gammas in sorted(make_profiles_N3().items()):
        L = build_L(H, gammas, N)
        zeros = int(np.sum(np.abs(np.linalg.eigvals(L)) < 1e-9))
        left = max(np.linalg.norm(L @ P) for P in projectors)
        log(f"{name:>12}  {', '.join(f'{g:.4f}' for g in gammas):>26}  {zeros:>16}  {left:>17.1e}")
        if zeros != N + 1 or left > 1e-12:
            raise RuntimeError("the steady states are not the sector projectors")
    log()
    log(f"The same {N + 1} projectors for every profile: what the state keeps in the end is")
    log("the weight the start had in each magnetisation sector, and nothing of the")
    log("rates. They can be read only while the state still moves.")
    log()


# ============================================================
# TEST 3: THE PALINDROMIC DECODER
# ============================================================
def run_test_3(N=4):
    """Do the amplitudes of the palindromic modes read the per-site rates?

    The amplitudes are the coefficients c_k of rho0 = sum_k c_k R_k in the
    eigenvectors R_k of L. Modes that share an eigenvalue own a space together,
    and how it is split into single modes is the eigensolver's choice: their
    amplitudes are tried as they come, by size, pair by pair.

    A mode that stands alone at its eigenvalue has a piece of the start of its
    own, c_k R_k, whatever length and phase R_k is given. It is read along the
    same mode at equal rates (by that mode's left eigenvector): one complex
    number per lone mode, phase included. The mode at equal rates is taken at
    length 1; the condition numbers below belong to that unit.

    The number of ones on either side of rho = sum rho_ab |a><b| never changes,
    whatever the rates, so L falls into (N+1)^2 blocks, and most modes that share
    an eigenvalue share it with a mode of another block. So the same reading is
    done once more block by block, in the blocks the start lies in, with every mode
    that stands alone in its own block: the block modes below.

    All three are asked how they answer a smaller and smaller change of one rate,
    and then for three profiles.
    """
    log("=" * 70)
    log(f"TEST 3: THE PALINDROMIC DECODER (N={N})")
    log("=" * 70)
    log()

    bonds = [(i, i+1) for i in range(N-1)]
    H = build_H_heisenberg(N, bonds)
    d = 2 ** N
    d2 = d * d

    # Initial state: Bell on sites 0-1, rest |0>
    psi0 = np.zeros(d, dtype=complex)
    psi0[0] = 1.0 / np.sqrt(2)  # |0000>
    idx_11 = (1 << (N-1)) + (1 << (N-2))  # sites 0,1 = |1>
    psi0[idx_11] = 1.0 / np.sqrt(2)
    rho0_vec = np.outer(psi0, psi0.conj()).flatten()

    def modes(gammas, order=None):
        """Eigenvalues, modes, left modes, amplitudes; `order` renumbers the basis states first."""
        L, v = build_L(H, gammas, N), rho0_vec
        if order is not None:
            L, v = L[np.ix_(order, order)], v[order]
        evals, R = np.linalg.eig(L)
        left = np.linalg.inv(R)
        return evals, R, left, left @ v

    # Reference gamma
    g0 = 0.05
    gammas_ref = np.full(N, g0)
    Sg_ref = sum(gammas_ref)
    evals_ref, R_ref, left_ref, _ = modes(gammas_ref)

    # Verify palindrome
    err, n_p, n_t = palindrome_err(evals_ref, Sg_ref)
    log(f"Reference (uniform gamma={g0}): palindrome {n_p}/{n_t}, err={err:.2e}")
    distinct = len(set(zip(np.round(evals_ref.real, 6) + 0.0,
                           np.round(evals_ref.imag, 6) + 0.0)))
    nearest = np.array([np.sort(np.abs(evals_ref - e))[1] for e in evals_ref])
    lone = np.nonzero(nearest > 1e-6)[0]
    log(f"Distinct eigenvalues: {distinct} of {d2}")
    log(f"Modes standing alone at theirs: {len(lone)}; sharing one: {d2 - len(lone)}")
    log(f"Nearest neighbour of a lone mode: {nearest[lone].min():.1e} or more; of a sharing one: "
        f"{np.delete(nearest, lone).max():.0e} or less")

    # Build palindromic pairs; a mode at the centre is its own partner only when no other is left
    pairs = []
    used = set()
    for k in range(d2):
        if k in used: continue
        target = -(evals_ref[k] + 2 * Sg_ref)
        dists = np.abs(evals_ref - target)
        for u in used: dists[u] = 1e30
        own, dists[k] = dists[k], 1e30
        j = np.argmin(dists)
        if dists[j] < 1e-6:
            pairs.append((k, j))
            used.add(k); used.add(j)
        elif own < 1e-6:
            pairs.append((k, k))
            used.add(k)
    shared = [(k, j) for k, j in pairs if not (k in lone and j in lone)]
    log(f"Palindromic pairs: {len(pairs)}, of lone modes {len(pairs) - len(shared)}, "
        f"of modes that share {len(shared)}")
    log()

    def by_size(gammas, order=None):
        """|c| summed over each pair of sharing modes, every mode found by the closest eigenvalue."""
        evals, _, _, c = modes(gammas, order)
        size = lambda k: abs(c[np.argmin(np.abs(evals - evals_ref[k]))])
        return np.array([size(k) + (size(j) if j != k else 0) for k, j in shared])

    def pieces(cells, ref, gammas, order):
        """The piece of the start in the lone modes of one part of L, read along those modes at equal rates."""
        alone, R0, left0 = ref
        cells = cells if order is None else cells[np.argsort(np.argsort(order)[cells])]
        L = build_L(H, gammas, N)[np.ix_(cells, cells)]
        _, R = np.linalg.eig(L)
        left = np.linalg.inv(R)
        c = left @ rho0_vec[cells]
        back = np.argsort(cells)
        R, left = R[back], left[:, back]
        there, here = left0[alone] @ R, (left @ R0[:, alone]).T
        share = np.abs(there * here)
        m = np.argmax(share, axis=1)
        piece = there[np.arange(len(alone)), m] * c[m]
        if share.shape[1] > 1:      # a mode that has gone over into two alike has no successor to be read along
            piece[np.sort(share, axis=1)[:, -2] > 0.5 * share.max(axis=1)] = np.nan
        return piece

    def lone_pieces(gammas, order=None):
        return pieces(np.arange(d2), (lone, R_ref, left_ref), gammas, order)

    # The blocks: ones in the row and ones in the column of rho
    ones = np.array([bin(a).count('1') for a in range(d)])
    row_ones, col_ones = np.repeat(ones, d), np.tile(ones, d)
    parts, in_blocks, reached = [], 0, 0
    L_ref = build_L(H, gammas_ref, N)
    for p, q in iprod(range(N + 1), repeat=2):
        cells = np.nonzero((row_ones == p) & (col_ones == q))[0]
        rest = np.delete(np.arange(d2), cells)
        assert not L_ref[np.ix_(rest, cells)].any(), "L leaves the block"
        e, R = np.linalg.eig(L_ref[np.ix_(cells, cells)])
        gap = np.array([np.sort(np.abs(e - x))[1] if len(e) > 1 else np.inf for x in e])
        alone = np.nonzero(gap > 1e-6)[0]
        in_blocks += len(alone)
        if np.abs(rho0_vec[cells]).max() > 0:
            parts.append((cells, (alone, R, np.linalg.inv(R))))
            reached += len(cells)
    fed_alone = sum(len(ref[0]) for _, ref in parts)

    def block_pieces(gammas, order=None):
        return np.concatenate([pieces(cells, ref, gammas, order) for cells, ref in parts])

    weight = np.abs(R_ref[:, lone]) ** 2
    home = sorted({(int(row_ones[i]), int(col_ones[i])) for i in np.nonzero(weight.sum(axis=1) > 1e-20)[0]})
    log(f"Block by block (ones on either side of rho), modes standing alone in their own: {in_blocks} of {d2}")
    log(f"The start lies in {len(parts)} blocks, which hold {reached} modes; alone in their own: {fed_alone}")
    log(f"The {len(lone)} that stand alone in the whole spectrum lie in the block{'s' if len(home) > 1 else ''} "
        + ", ".join(f"({p}, {q})" for p, q in home))
    log()

    log("--- Same rates, same state, basis states renumbered ---")
    log()
    log(f"  {'':>14}  {'lone modes':>12}  {'block modes':>12}  {'sharing, by size':>16}")
    rng = np.random.default_rng(1)
    size_ref, pieces_ref, block_ref = by_size(gammas_ref), lone_pieces(gammas_ref), block_pieces(gammas_ref)
    moved = 0.0
    for trial in range(3):
        order = rng.permutation(d2)
        one = np.linalg.norm(lone_pieces(gammas_ref, order) - pieces_ref)
        by_block = np.linalg.norm(block_pieces(gammas_ref, order) - block_ref)
        two = np.linalg.norm(by_size(gammas_ref, order) - size_ref)
        moved = max(moved, two)
        log(f"  {'renumbering ' + str(trial + 1):>14}  {one:>12.1e}  {by_block:>12.1e}  {two:>16.1e}")
    log(f"  {'their length':>14}  {np.linalg.norm(pieces_ref):>12.1e}  {np.linalg.norm(block_ref):>12.1e}  {np.linalg.norm(size_ref):>16.1e}")
    log("  How the sharing modes are split is the solver's choice: their figures come out")
    log("  otherwise with another number of threads.")
    log()

    # Response matrix: column = site, change of the reading / change of that rate
    log("--- Response of the reading to one rate, against the step ---")
    log()
    real = lambda z: np.concatenate([z.real, z.imag])
    readings = {'sharing, by size': by_size, 'lone modes': lambda g: real(lone_pieces(g)),
                'block modes': lambda g: real(block_pieces(g))}

    def response(read, step):
        base = read(gammas_ref)
        return np.column_stack([(read(gammas_ref + step * np.eye(N)[q]) - base) / step for q in range(N)])

    responses, settles, condition = {}, {}, {}
    for name, read in readings.items():
        log(f"  {name}")
        log(f"  {'step':>8}  {'singular values':<44}  largest x step")
        svs = []
        for step in (1e-3, 1e-4, 1e-5, 1e-6):
            responses[name] = response(read, step)
            sv = np.linalg.svd(responses[name], compute_uv=False)
            svs.append(sv)
            log(f"  {step:>8.0e}  {', '.join(f'{s:.4f}' for s in sv):<44}  {sv[0] * step:.1e}")
        settles[name], condition[name] = (np.max(svs, 0) < 2 * np.min(svs, 0)).all(), sv[0] / sv[-1]
        if settles[name]:
            log(f"  They settle: the reading has a derivative, condition number {condition[name]:.1f}")
            log("  (read along the same modes at equal rates, by their left eigenvectors, those modes at length 1).")
        elif svs[-1][0] < 2 * svs[0][0]:
            log("  NOT ALL OF THEM SETTLE: one is zero, or these steps are too coarse for it.")
        else:
            log("  NOT A DERIVATIVE: they grow as the step falls. The reading jumps by the")
            log("  same amount however small the change of the rate.")
        log()

    # Turning the chain end to end and flipping every bit leaves L at equal rates, and the start's piece in the lone modes' block
    fed = np.abs(pieces_ref) > 1e-9
    log(f"  Of the {len(lone)} lone modes the start feeds {fed.sum()} at equal rates and leaves {(~fed).sum()} empty.")
    for name, rows in ((f"the {fed.sum()} fed", fed), (f"the {(~fed).sum()} empty", ~fed)):
        J = responses['lone modes'][np.concatenate([rows, rows])]
        even = np.linalg.norm(J + J[:, ::-1]) / 2
        odd = np.linalg.norm(J - J[:, ::-1]) / 2
        log(f"  {name + ':':<14}  answer to the rates' sums end to end {even:.4f}, to their differences {odd:.4f}")
    log()

    # Test decoder on known profiles
    log("--- Decoder test: recover the change of the rates from the reading ---")
    log()
    test_profiles = {
        'gradient': [0.03, 0.05, 0.07, 0.05],
        'one_hot':  [0.05, 0.05, 0.05, 0.15],
        'shifted':  [0.06, 0.06, 0.06, 0.06],
    }
    sizes = (1.0, 0.1, 0.01)
    off = {name: {} for name in readings}
    log(f"  how far off, in % of the change{'':<8}" + "".join(f"{'all of it' if s == 1 else f'x {s:g}':>12}" for s in sizes))
    for profile, gammas in test_profiles.items():
        change = np.array(gammas) - gammas_ref
        log(f"  {profile}: change {np.round(change, 5)}")
        for name, read in readings.items():
            decode = np.linalg.pinv(responses[name])
            base = read(gammas_ref)
            off[name][profile] = [np.linalg.norm(decode @ (read(gammas_ref + s * change) - base) - s * change)
                                  / np.linalg.norm(s * change) for s in sizes]
            log(f"    from the {name:<30}" + "".join(f"{'split':>12}" if np.isnan(x) else f"{100 * x:>11.1f}%" for x in off[name][profile]))
    log("  split: under a change that large a followed mode goes over into two, in equal parts, and neither is it.")
    log()
    within = {name: [sum(row[i] < 0.1 for row in rows.values()) for i in range(len(sizes))] for name, rows in off.items()}
    for name, counts in within.items():
        log(f"  Within 10% from the {name}: {', '.join(str(c) for c in counts)} of {len(test_profiles)}")
    log()
    assert settles['lone modes'] and settles['block modes'], "a reading with its phase does not settle, or leaves a rate unanswered"
    assert moved > 0.01, "the sharing modes are read alike in every order of the basis states"
    return {'alone': len(lone), 'sharing': d2 - len(lone), 'settles': settles, 'sites': N,
            'reached': reached, 'fed_alone': fed_alone, 'blocks': len(parts),
            'condition': condition, 'within': within, 'profiles': len(test_profiles)}


# ============================================================
# TEST 4: OPTIMAL RECEIVER STATE
# ============================================================
def run_test_4(N=3):
    log("=" * 70)
    log(f"TEST 4: OPTIMAL RECEIVER STATE (N={N})")
    log("=" * 70)
    log()

    bonds = [(i, i+1) for i in range(N-1)]
    H = build_H_heisenberg(N, bonds)
    d = 2 ** N
    d2 = d * d

    gammas_ref = [0.05, 0.05, 0.05]
    gammas_pert = [0.05, 0.05, 0.06]  # tiny change at site 2
    Sg_ref = sum(gammas_ref)
    Sg_pert = sum(gammas_pert)

    L_ref = build_L(H, gammas_ref, N)
    L_pert = build_L(H, gammas_pert, N)

    # Test states
    up = np.array([1, 0], dtype=complex)
    dn = np.array([0, 1], dtype=complex)
    plus = (up + dn) / np.sqrt(2)

    def kron_list(vecs):
        r = vecs[0]
        for v in vecs[1:]: r = np.kron(r, v)
        return r

    test_states = {}
    # |100>
    test_states['|100>'] = kron_list([dn, up, up])
    # |0> x Bell(1,2)
    bell = np.zeros(d, dtype=complex)
    bell[0] = 1/np.sqrt(2); bell[3] = 1/np.sqrt(2)  # |000> + |011>
    test_states['|0>Bell(12)'] = bell
    # GHZ
    ghz = np.zeros(d, dtype=complex)
    ghz[0] = 1/np.sqrt(2); ghz[d-1] = 1/np.sqrt(2)
    test_states['GHZ'] = ghz
    # W state
    w = np.zeros(d, dtype=complex)
    w[1] = 1/np.sqrt(3); w[2] = 1/np.sqrt(3); w[4] = 1/np.sqrt(3)
    test_states['W'] = w
    # |+++>
    test_states['|+++>'] = kron_list([plus, plus, plus])
    # Computational |010>
    s010 = np.zeros(d, dtype=complex); s010[2] = 1.0
    test_states['|010>'] = s010

    # Measurement times
    t_measure = np.linspace(0.5, 30, 60)

    log(f"Distinguishability ||rho_ref(t) - rho_pert(t)|| for each initial state:")
    log()

    best_state = None; best_max_dist = 0; best_time = 0

    log(f"{'State':>14}  {'t_max_dist':>10}  {'max_dist':>10}  "
        f"{'t=1':>8}  {'t=5':>8}  {'t=10':>8}")
    log("-" * 65)

    for sname, psi0 in test_states.items():
        rho0 = np.outer(psi0, psi0.conj())
        rho0_vec = rho0.flatten()

        dists = []
        for t in t_measure:
            rho_ref = (expm(L_ref * t) @ rho0_vec).reshape(d, d)
            rho_pert = (expm(L_pert * t) @ rho0_vec).reshape(d, d)
            dist = np.linalg.norm(rho_ref - rho_pert)
            dists.append(dist)

        dists = np.array(dists)
        max_dist = np.max(dists)
        t_max = t_measure[np.argmax(dists)]

        # Values at specific times
        d1 = dists[np.argmin(np.abs(t_measure - 1))]
        d5 = dists[np.argmin(np.abs(t_measure - 5))]
        d10 = dists[np.argmin(np.abs(t_measure - 10))]

        log(f"{sname:>14}  {t_max:>10.2f}  {max_dist:>10.6f}  "
            f"{d1:>8.6f}  {d5:>8.6f}  {d10:>8.6f}")

        if max_dist > best_max_dist:
            best_max_dist = max_dist
            best_state = sname
            best_time = t_max

    log()
    log(f"Largest of these six, for the change on site 2: {best_state} (max dist = {best_max_dist:.6f} "
        f"at t = {best_time:.2f})")
    log()

    # Fisher information for each state at optimal time
    log("--- Fisher information of the populations about gamma_2, at t = 5 ---")
    log()

    dg = 1e-5
    gammas_p = [0.05, 0.05, 0.05 + dg]
    L_p = build_L(H, gammas_p, N)
    t_fish = 5.0

    log(f"{'State':>14}  {'F(gamma_2)':>12}  {'Sensitivity':>12}")
    log("-" * 42)

    for sname, psi0 in test_states.items():
        rho0 = np.outer(psi0, psi0.conj())
        rho0_vec = rho0.flatten()

        rho_0 = (expm(L_ref * t_fish) @ rho0_vec).reshape(d, d)
        rho_p = (expm(L_p * t_fish) @ rho0_vec).reshape(d, d)

        # Classical Fisher info from diagonal (populations)
        p0 = np.real(np.diag(rho_0))
        pp = np.real(np.diag(rho_p))
        dp = (pp - p0) / dg

        fisher = 0
        for k in range(d):
            if p0[k] > 1e-12:
                fisher += dp[k] ** 2 / p0[k]

        sensitivity = np.linalg.norm(rho_p - rho_0) / dg

        log(f"{sname:>14}  {fisher:>12.4f}  {sensitivity:>12.4f}")

    log()


# ============================================================
# TEST 2: TRANSIENT SIGNATURES
# ============================================================
def run_test_2(N=3):
    log("=" * 70)
    log(f"TEST 2: TRANSIENT SIGNATURES (N={N})")
    log("=" * 70)
    log()

    bonds = [(i, i+1) for i in range(N-1)]
    H = build_H_heisenberg(N, bonds)
    d = 2 ** N
    all_idx, pmats, d_val = build_pauli_basis(N)
    num = 4 ** N

    # Initial state |0> x Bell(1,2)
    psi0 = np.zeros(d, dtype=complex)
    psi0[0] = 1/np.sqrt(2); psi0[3] = 1/np.sqrt(2)
    rho0 = np.outer(psi0, psi0.conj())
    rho0_vec = rho0.flatten()

    # Profiles to compare
    profiles = {
        'uniform':  [0.05, 0.05, 0.05],
        'gradient': [0.02, 0.05, 0.08],
        'one_hot':  [0.001, 0.001, 0.1],
    }

    times = [0, 1, 2, 5, 10, 20, 50, 100, 200]

    log("Start: |0> on site 0, (|00> + |11>)/sqrt(2) on sites 1 and 2. Rates of the three sites:")
    for name, gammas in profiles.items():
        log(f"  {name}: {gammas}")
    log()

    # 1. Pairwise distinguishability over time
    log("--- Pairwise distinguishability vs time ---")
    log()

    profile_names = sorted(profiles.keys())
    header = f"{'t':>8}"
    for i in range(len(profile_names)):
        for j in range(i+1, len(profile_names)):
            header += f"  {profile_names[i][:4]}v{profile_names[j][:4]:>8}"
    log(header)
    log("-" * 50)

    # Precompute Ls
    Ls = {name: build_L(H, gammas, N) for name, gammas in profiles.items()}

    for t in times:
        rhos = {}
        for name, L in Ls.items():
            rhos[name] = (expm(L * t) @ rho0_vec).reshape(d, d)

        row = f"{t:>8.1f}"
        for i in range(len(profile_names)):
            for j in range(i+1, len(profile_names)):
                dist = np.linalg.norm(rhos[profile_names[i]] - rhos[profile_names[j]])
                row += f"  {dist:>13.6f}"
        log(row)

    log()

    # 2. Antenna components: which Paulis are most sensitive?
    t_ant = 10.0
    dg = 1e-4
    gammas_base = [0.05, 0.05, 0.05]

    log(f"--- Antenna components at t = {t_ant:.0f} ---")
    log(f"(from this start, at the rates {gammas_base}: change of Tr(P rho)/{d_val} per unit of one site's")
    log("rate; Total is the root of the sum of the three squares, and the largest stand first)")
    log()

    L_base = build_L(H, gammas_base, N)
    rho_base = (expm(L_base * t_ant) @ rho0_vec).reshape(d, d)

    sensitivities = np.zeros((num, N))  # Pauli x site
    for site in range(N):
        gammas_p = list(gammas_base)
        gammas_p[site] += dg
        L_p = build_L(H, gammas_p, N)
        rho_p = (expm(L_p * t_ant) @ rho0_vec).reshape(d, d)
        for a, idx in enumerate(all_idx):
            val_base = np.real(np.trace(pmats[a] @ rho_base) / d_val)
            val_pert = np.real(np.trace(pmats[a] @ rho_p) / d_val)
            sensitivities[a, site] = (val_pert - val_base) / dg

    # Total sensitivity per Pauli
    total_sens = np.linalg.norm(sensitivities, axis=1)
    order = np.argsort(-total_sens)

    log(f"{'Pauli':>8}  {'Total':>10}  {'Site 0':>10}  {'Site 1':>10}  {'Site 2':>10}")
    log("-" * 55)
    for rank in range(min(16, num)):
        a = order[rank]
        name = pauli_name(all_idx[a])
        log(f"{name:>8}  {total_sens[a]:>10.6f}  "
            f"{sensitivities[a,0]:>10.6f}  {sensitivities[a,1]:>10.6f}  "
            f"{sensitivities[a,2]:>10.6f}")

    log()
    log("Antenna components are those Pauli observables that change most")
    log("when a single site's gamma is perturbed.")
    zzz = next(a for a, idx in enumerate(all_idx) if pauli_name(idx) == 'Z' * N)
    parity = [np.real(np.trace(pmats[zzz] @ r)) for r in (rho0, rho_base)]
    if np.allclose(parity, 1.0, atol=1e-9):
        top = np.abs(sensitivities[order[:16]])
        readings = sum(not any(np.allclose(top[i], top[j], atol=1e-7) for j in range(i)) for i in range(len(top)))
        log(f"{'Z' * N} is 1 at the start and at t = {t_ant:.0f}, so an observable and its product with {'Z' * N} are")
        log(f"one reading, up to sign: the {len(top)} rows above are {readings} readings.")
    log()

    # 3. Oscillation frequency invariance
    log("--- Oscillation frequency check ---")
    log("Do the frequencies above 0.01 change with the gamma profile?")
    log()

    found, slow = {}, {}
    for name, gammas in profiles.items():
        L = build_L(H, gammas, N)
        evals = np.linalg.eigvals(L)
        found[name] = sorted(set(round(float(abs(f)), 4) for f in evals.imag if abs(f) > 0.01))
        slow[name] = [float(abs(f)) for f in evals.imag if 1e-6 < abs(f) <= 0.01]
        log(f"  {name}: {len(found[name])} distinct frequencies: {found[name][:6]}")

    assert all(len(f) == len(found['uniform']) for f in found.values()), "the profiles differ in the number of frequencies above 0.01"
    shift = max(abs(a - b) for f in found.values() for a, b in zip(f, found['uniform']))
    log(f"Largest distance of a sorted list from the uniform profile's, place by place: {shift:.4f}")
    log("Below 0.01 a mode stands still or turns slowly. Turning there: "
        + ", ".join(f"{name} {len(v)}" + (f" (at {max(v):.4f})" if v else "") for name, v in slow.items()))
    log()
    return shift, slow


# ============================================================
# TEST 5: REAL IBM HARDWARE T2* AS SIGNAL
# ============================================================
def run_test_5(N=3):
    log("=" * 70)
    log(f"TEST 5: IBM HARDWARE T2* AS SIGNAL (N={N})")
    log("=" * 70)
    log()

    bonds = [(i, i+1) for i in range(N-1)]
    H = build_H_heisenberg(N, bonds)
    d = 2 ** N

    # Real IBM ibm_torino calibration data (March 2026)
    # T2* in microseconds, gamma = 1/T2* in MHz
    log("IBM ibm_torino T2* data (Ramsey measurements):")
    log()

    # March 18 (same-day calibration)
    t2_mar18 = {'Q80': 17.356, 'Q102': 26.415}
    # March 12 (6 days earlier)
    t2_mar12 = {'Q80': 11.013, 'Q102': 15.441}
    # Feb 9 (historical)
    t2_feb09 = {'Q52': 110.0}

    log("  March 18: Q80 = 17.356 us, Q102 = 26.415 us")
    log("  March 12: Q80 = 11.013 us, Q102 = 15.441 us")
    log("  Feb 9:    Q52 = 110.0 us")
    log()

    # Build three gamma profiles from real data
    # Scenario 1: Q52-Q80-Q102 chain (hypothetical), March 12 + Feb 9 data
    # Scenario 2: Q80-Q102-Q80_mirror (using March 18 data, assuming mirror qubit)
    # Scenario 3: Temporal drift (March 12 vs March 18 for same qubits)

    # Convert T2* to gamma (in same units as Hamiltonian J=1).
    #
    # This conversion is INVARIANT under the T2 -> gamma rate convention, and
    # that is worth stating rather than leaving for the next sweep to
    # rediscover. Only the RATIOS of the rates survive here: the profile is
    # rescaled so that mean(gamma) hits the canonical gamma_0 = 0.05, so a
    # common factor on every raw rate cancels in raw/mean(raw). Feeding
    # 1/(2*T2) instead of 1/T2 changes this function's output by exactly 0.0
    # (verified: the whole script's output is byte-identical apart from its
    # timestamp). The factor 2.0 is written in anyway, so the file is on the
    # house book and a grep for the trap does not stop here.
    # See docs/GLOSSARY.md, "The T2 -> gamma conversion".
    #
    # SEPARATE and NOT addressed: these are T2* (Ramsey) numbers, not T2echo.
    # That is a different measurement of the chip and a different question from
    # the rate convention; since only ratios survive the rescale, it does not
    # affect this script either, but do not let the two twos merge elsewhere.

    def t2_to_gammas(t2_values, target_mean=0.05):
        raw = [1.0 / (2.0 * t) for t in t2_values]
        scale = target_mean / np.mean(raw)
        return [r * scale for r in raw]

    scenarios = {}

    # Scenario A: March 12 data (Q80, Q102) + estimated third qubit
    # Use geometric interpolation for missing Q between them
    t2_A = [t2_mar12['Q80'], np.sqrt(t2_mar12['Q80'] * t2_mar12['Q102']),
            t2_mar12['Q102']]
    scenarios['Mar12_chain'] = t2_to_gammas(t2_A)

    # Scenario B: March 18 data (same qubits)
    t2_B = [t2_mar18['Q80'], np.sqrt(t2_mar18['Q80'] * t2_mar18['Q102']),
            t2_mar18['Q102']]
    scenarios['Mar18_chain'] = t2_to_gammas(t2_B)

    # Scenario C: Uniform (control)
    scenarios['uniform'] = [0.05, 0.05, 0.05]

    # Scenario D: One good qubit (Q52) + two noisy (Q80 Mar12)
    t2_D = [t2_feb09['Q52'], t2_mar12['Q80'], t2_mar12['Q80']]
    scenarios['Q52_Q80_Q80'] = t2_to_gammas(t2_D)

    for name, gammas in scenarios.items():
        Sg = sum(gammas)
        L = build_L(H, gammas, N)
        evals = np.linalg.eigvals(L)
        err, n_p, n_t = palindrome_err(evals, Sg)
        rates = -evals.real

        log(f"--- {name}: gamma = [{', '.join(f'{g:.5f}' for g in gammas)}] ---")
        log(f"Sg = {Sg:.5f}")
        log(f"Palindrome: {n_p}/{n_t} paired, err = {err:.2e}")

        # Band structure
        unique_rates = len(np.unique(np.round(rates, 6)))
        bw = np.max(rates) - np.min(rates[rates > 1e-8]) if np.any(rates > 1e-8) else 0
        log(f"Distinct rate levels: {unique_rates}, Bandwidth: {bw:.6f}")

        # Frequencies
        freqs = sorted(set(round(abs(f), 4) for f in evals.imag if abs(f) > 0.01))
        log(f"Distinct frequencies: {len(freqs)}")
        log()

    # Compare scenarios: how different are the spectra?
    log("--- Spectral differences between scenarios ---")
    log()

    scenario_evals = {}
    for name, gammas in scenarios.items():
        L = build_L(H, gammas, N)
        scenario_evals[name] = np.sort(np.linalg.eigvals(L).real)

    names = sorted(scenarios.keys())
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            diff = np.max(np.abs(scenario_evals[names[i]] - scenario_evals[names[j]]))
            log(f"  ||{names[i]} - {names[j]}|| = {diff:.6f}")

    log()

    # Temporal drift: March 12 vs March 18
    log("--- Temporal drift analysis ---")
    log(f"Q80 T2*: {t2_mar12['Q80']:.1f} us (Mar 12) -> "
        f"{t2_mar18['Q80']:.1f} us (Mar 18), "
        f"change = {(t2_mar18['Q80']-t2_mar12['Q80'])/t2_mar12['Q80']*100:.0f}%")
    log(f"Q102 T2*: {t2_mar12['Q102']:.1f} us (Mar 12) -> "
        f"{t2_mar18['Q102']:.1f} us (Mar 18), "
        f"change = {(t2_mar18['Q102']-t2_mar12['Q102'])/t2_mar12['Q102']*100:.0f}%")

    diff_temporal = np.max(np.abs(
        scenario_evals['Mar12_chain'] - scenario_evals['Mar18_chain']))
    log(f"Spectral change: ||Mar12 - Mar18|| = {diff_temporal:.6f}")
    log()

    log("Both T2* rose between the two dates. That is one change of two qubits;")
    log("two dates cannot tell a drift from a jump or a rhythm. The spectral change")
    log("above is that of the profile's shape, the mean rate being set to 0.05 on both.")
    log()

    # What does the noise "say"? Asymmetry analysis
    log("--- Noise asymmetry analysis ---")
    log("How asymmetric is each real noise profile?")
    log()

    for name, gammas in scenarios.items():
        if name == 'uniform': continue
        asym = np.std(gammas) / np.mean(gammas)
        ratio = max(gammas) / min(gammas)
        log(f"  {name}: gamma ratio = {ratio:.2f}, "
            f"asymmetry = {asym:.4f}")

    log()


# ============================================================
# MAIN
# ============================================================
if __name__ == "__main__":
    t0 = time.time()
    log("Reading the 30%: Decoding the Noise as Information")
    log(f"Started: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log()

    t1 = time.time()
    run_test_1()
    log(f"[Test 1 completed in {time.time() - t1:.1f}s]")
    log()

    t3 = time.time()
    decoder = run_test_3()
    log(f"[Test 3 completed in {time.time() - t3:.1f}s]")
    log()

    t4 = time.time()
    run_test_4()
    log(f"[Test 4 completed in {time.time() - t4:.1f}s]")
    log()

    t2 = time.time()
    freq_shift, slow_modes = run_test_2()
    log(f"[Test 2 completed in {time.time() - t2:.1f}s]")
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
    log("Test 1: Steady State")
    log("  For Heisenberg + Z-dephasing on every site, the steady state keeps the")
    log("  weights of the magnetisation sectors and nothing of the rates.")
    log()
    log("Test 3: Palindromic Decoder")
    log(f"  At equal rates {decoder['sharing']} of the {decoder['alone'] + decoder['sharing']} modes share an eigenvalue. Their amplitudes")
    log(f"  {'settle' if decoder['settles']['sharing, by size'] else 'jump'} under a small change of a rate, and renumbering the basis states")
    log("  changes them: which of several equal modes is read, and how they are split, is")
    log("  the solver's choice.")
    log(f"  Taken block by block, {decoder['fed_alone']} of the {decoder['reached']} modes in the start's blocks stand alone. Read with their")
    log("  phase, by the left eigenvectors of the same modes at equal rates, those modes at")
    log(f"  length 1, they answer all {decoder['sites']} rates")
    log(f"  (condition number {decoder['condition']['block modes']:.1f}), for small changes; so do the {decoder['alone']} that stand alone in")
    log(f"  the whole spectrum ({decoder['condition']['lone modes']:.1f}). Of the {decoder['profiles']} test profiles, taken whole, at a tenth and at a")
    log("  hundredth, the block modes")
    log(f"  give back {', '.join(str(n) for n in decoder['within']['block modes'])} to within 10%, the {decoder['alone']} alone "
        f"{', '.join(str(n) for n in decoder['within']['lone modes'])}, the sharing ones {', '.join(str(n) for n in decoder['within']['sharing, by size'])}.")
    log("  Observables answer without any modes: see channel_capacity.py and GAMMA_AS_SIGNAL.md.")
    log()
    log("Test 4: Optimal Receiver")
    log("  Different initial states have different sensitivities to gamma.")
    log("  The best receiver maximizes distinguishability at finite time.")
    log()
    log("Test 2: Transient Signatures")
    log("  From |0> and a Bell pair on the other two sites, the profiles are told apart")
    log("  while the state still moves; at t = 200 the states they lead to agree to six decimals.")
    log(f"  The oscillation frequencies above 0.01, each profile's sorted, lie at most {freq_shift:.4f}")
    log("  from the uniform profile's, place by place. Below 0.01, modes that stand still at")
    log(f"  equal rates turn at up to {max(max(v, default=0.0) for v in slow_modes.values()):.4f}.")
    log()
    log("Test 5: IBM Hardware")
    log("  The spectra pair at these T2* values, as in this model they do at any set of rates.")
    log("  The T2* of both qubits rose between two dates six days apart.")
    log()

    log(f"Total runtime: {time.time() - t0:.1f}s")
    log("Results: simulations/results/reading_the_30_percent.txt")
    _outf.close()
