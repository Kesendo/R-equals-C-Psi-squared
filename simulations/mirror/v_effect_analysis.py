"""
The V-Effect: What Emerges from Broken Palindromic Symmetry?
=============================================================
Section 1: Anatomy of the break (14 broken cases at N=3; where the two bonds meet)
Section 2: Structure in the error (its order in gamma, spectral fingerprint)
Section 3: New symmetries after the break
Section 4: The bifurcation point (alpha sweep)
Section 5: Broken vs unbroken comparison
Section 6: Does the N=2 Choi rank tell what breaks at N=3?

Script: simulations/mirror/v_effect_analysis.py
Output: simulations/results/v_effect_analysis.txt
"""
import os
import numpy as np
from itertools import product as iproduct
from datetime import datetime
from scipy.optimize import linear_sum_assignment

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "results", "v_effect_analysis.txt")
f = open(OUT, "w", buffering=1)


def log(msg=""):
    print(msg, flush=True)
    f.write(msg + "\n")
    f.flush()


# ============================================================
# PAULI BASICS
# ============================================================
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
PAULIS = [I2, sx, sy, sz]
NAMES = ['I', 'X', 'Y', 'Z']
PM = {'I': I2, 'X': sx, 'Y': sy, 'Z': sz}
H_LABELS = ['XX', 'XY', 'XZ', 'YX', 'YY', 'YZ', 'ZX', 'ZY', 'ZZ']

PI_PERM = {0: 1, 1: 0, 2: 3, 3: 2}
PI_SIGN = {0: 1, 1: 1, 2: 1j, 3: 1j}


def xy_weight(indices):
    return sum(1 for i in indices if i in (1, 2))


# ============================================================
# FAST LINDBLADIAN (computational basis, vectorized)
# ============================================================
def site_op(op, site, N):
    """Single-site operator embedded in N-site space."""
    ops = [I2] * N
    ops[site] = op
    r = ops[0]
    for o in ops[1:]:
        r = np.kron(r, o)
    return r


def build_H_combo_Nsite(N, bonds, combo):
    """Build Hamiltonian for a two-term combo on given bonds."""
    t1, t2 = combo.split('+')
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for i, j in bonds:
        for label in [t1, t2]:
            ops = [I2] * N
            ops[i] = PM[label[0]]
            ops[j] = PM[label[1]]
            term = ops[0]
            for o in ops[1:]:
                term = np.kron(term, o)
            H += term
    return H


def build_H_combo_Nsite_weighted(N, bonds, combo, bond_weights):
    """Build with per-bond weight factors."""
    t1, t2 = combo.split('+')
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for (i, j), w in zip(bonds, bond_weights):
        for label in [t1, t2]:
            ops = [I2] * N
            ops[i] = PM[label[0]]
            ops[j] = PM[label[1]]
            term = ops[0]
            for o in ops[1:]:
                term = np.kron(term, o)
            H += w * term
    return H


def build_L_vec(H, gamma, N):
    """Vectorized Lindbladian in computational basis."""
    d = 2 ** N
    Id = np.eye(d)
    L = -1j * (np.kron(H, Id) - np.kron(Id, H.T))
    for k in range(N):
        Zk = site_op(sz, k, N)
        L += gamma * (np.kron(Zk, Zk.conj()) - np.eye(d * d))
    return L


# ============================================================
# PAULI-BASIS LINDBLADIAN AND PI (for Pi error computation)
# ============================================================
def build_pauli_basis(N):
    all_idx = list(iproduct(range(4), repeat=N))
    d = 2 ** N
    pmats = []
    for idx in all_idx:
        m = PAULIS[idx[0]]
        for i in idx[1:]:
            m = np.kron(m, PAULIS[i])
        pmats.append(m)
    return all_idx, pmats, d


def build_L_H_pauli(N, H, all_idx, pmats, d):
    num = 4 ** N
    L = np.zeros((num, num), dtype=complex)
    for b in range(num):
        comm = -1j * (H @ pmats[b] - pmats[b] @ H)
        for a in range(num):
            L[a, b] = np.trace(pmats[a] @ comm) / d
    return L


def build_Pi_persite(N, all_idx):
    num = len(all_idx)
    Pi = np.zeros((num, num), dtype=complex)
    for b, idx_b in enumerate(all_idx):
        mapped = tuple(PI_PERM[i] for i in idx_b)
        sign = 1
        for i in idx_b:
            sign *= PI_SIGN[i]
        a = all_idx.index(mapped)
        Pi[a, b] = sign
    return Pi


# ============================================================
# PALINDROME CHECKING
# ============================================================
def check_eigenvalue_pairing(evals, Sg, tol=1e-6):
    """Check palindromic eigenvalue pairing. Returns per-eigenvalue errors."""
    num = len(evals)
    pair_errors = np.zeros(num)
    pair_indices = -np.ones(num, dtype=int)

    for k in range(num):
        target = -(evals[k] + 2 * Sg)
        dists = np.abs(evals - target)
        best_j = np.argmin(dists)
        pair_errors[k] = dists[best_j]
        pair_indices[k] = best_j

    n_well_paired = int(np.sum(pair_errors < tol))
    return pair_errors, pair_indices, n_well_paired


def pi_palindrome_error(Pi, L, Sg):
    """||Pi L Pi^{-1} + L + 2Sg I|| / ||L||"""
    num = L.shape[0]
    Pi_inv = np.linalg.inv(Pi)
    E = Pi @ L @ Pi_inv + L + 2 * Sg * np.eye(num)
    norm_L = np.max(np.abs(L))
    return np.max(np.abs(E)) / norm_L if norm_L > 1e-15 else np.max(np.abs(E)), E


# ============================================================
# N=2 CHOI RANK (from boot_script_structure)
# ============================================================
def build_V(pmats, d):
    num = len(pmats)
    V = np.zeros((d * d, num), dtype=complex)
    for a, P in enumerate(pmats):
        V[:, a] = P.flatten()
    return V


def construct_Pi_eigvec(L_full, Sg, num):
    evals, R = np.linalg.eig(L_full)
    paired = np.zeros(num, dtype=bool)
    pair_map = -np.ones(num, dtype=int)
    for k in range(num):
        if paired[k]:
            continue
        target = -(evals[k] + 2 * Sg)
        best_j, best_d = -1, np.inf
        for j in range(k, num):
            if paired[j] and j != k:
                continue
            dd = abs(evals[j] - target)
            if dd < best_d:
                best_d, best_j = dd, j
        if best_j >= 0 and best_d < 1e-8:
            paired[k] = paired[best_j] = True
            pair_map[k] = best_j
            pair_map[best_j] = k
    n_paired = int(np.sum(paired))
    if n_paired < num:
        return None, n_paired
    R_inv = np.linalg.inv(R)
    P_eig = np.zeros((num, num), dtype=complex)
    seen = set()
    for k in range(num):
        j = pair_map[k]
        if k in seen:
            continue
        seen.add(k)
        seen.add(j)
        if k == j:
            P_eig[k, k] = 1.0
        else:
            P_eig[j, k] = 1.0
            P_eig[k, j] = 1.0
    return R @ P_eig @ R_inv, n_paired


def choi_rank_N2(Pi, V2, d2):
    """Compute site1|site2 operator SVD rank of Choi(Pi) for N=2."""
    S = V2 @ Pi @ V2.conj().T / d2
    J = S.reshape(d2, d2, d2, d2).transpose(0, 2, 1, 3).reshape(d2 * d2, d2 * d2) / d2
    J8 = J.reshape(2, 2, 2, 2, 2, 2, 2, 2)
    J_reord = J8.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(16, 16)
    J4 = J_reord.reshape(4, 4, 4, 4)
    M = J4.transpose(0, 2, 1, 3).reshape(16, 16)
    s = np.linalg.svd(M, compute_uv=False)
    rank = int(np.sum(s > 1e-8 * s[0])) if s[0] > 1e-15 else 0
    return rank


# ############################################################
# MAIN
# ############################################################
gamma = 0.05
N3 = 3
bonds3 = [(0, 1), (1, 2)]
Sg3 = N3 * gamma

log("=" * 90)
log("THE V-EFFECT: What Emerges from Broken Palindromic Symmetry?")
log(f"Date: {datetime.now()}")
log(f"N = {N3}, gamma = {gamma}, Sg = {Sg3}")
log("=" * 90)

# Pre-computation: build all 36 combos
all_combos = []
for i, t1 in enumerate(H_LABELS):
    for t2 in H_LABELS[i + 1:]:
        all_combos.append(f"{t1}+{t2}")

# Classify all 36 combos at N=3: compute Pi error and eigenvalue pairing
log(f"\n  Pre-computation: classifying all 36 combos at N=3...")

all_idx3, pmats3, d3 = build_pauli_basis(N3)
num3 = 4 ** N3
Pi3 = build_Pi_persite(N3, all_idx3)
Pi3_inv = np.linalg.inv(Pi3)

# Build L_H for each single term at N=3
log(f"  Building L_H for 9 single terms at N=3...")
L_H_single3 = {}
for label in H_LABELS:
    H_term = np.zeros((d3, d3), dtype=complex)
    for i, j in bonds3:
        ops = [I2] * N3
        ops[i] = PM[label[0]]
        ops[j] = PM[label[1]]
        term = ops[0]
        for o in ops[1:]:
            term = np.kron(term, o)
        H_term += term
    L_H_single3[label] = build_L_H_pauli(N3, H_term, all_idx3, pmats3, d3)
log(f"  Done.")

L_D_diag3 = np.array([-2 * gamma * xy_weight(idx) for idx in all_idx3])

combo_data = {}
broken_combos = []
palindromic_combos = []

for combo in all_combos:
    t1, t2 = combo.split('+')
    L_H_c = L_H_single3[t1] + L_H_single3[t2]
    L_full = L_H_c.copy()
    for a in range(num3):
        L_full[a, a] += L_D_diag3[a]

    # Per-site Pi error
    E = Pi3 @ L_full @ Pi3_inv + L_full + 2 * Sg3 * np.eye(num3)
    pi_err = np.max(np.abs(E)) / np.max(np.abs(L_full))

    # Eigenvalue pairing
    evals = np.linalg.eigvals(L_full)
    pe, pi_idx, n_wp = check_eigenvalue_pairing(evals, Sg3)

    is_broken = pi_err > 1e-8
    combo_data[combo] = {
        'pi_err': pi_err, 'evals': evals, 'pair_errors': pe,
        'n_well_paired': n_wp, 'L_full': L_full, 'L_H': L_H_c,
        'E': E, 'is_broken': is_broken
    }
    if is_broken:
        broken_combos.append(combo)
    else:
        palindromic_combos.append(combo)

log(f"  The one per-site Pi fails at N=3: {len(broken_combos)}/36")
log(f"  It holds at N=3: {len(palindromic_combos)}/36")


# ################################################################
# SECTION 1: Anatomy of the Break
# ################################################################
log()
log("=" * 90)
log("SECTION 1: Anatomy of the Break")
log("=" * 90)

log(f"\n  {'Combo':>10}  {'Pi err':>10}  {'Well-paired':>12}  {'Orphaned':>9}  "
    f"{'Max pair err':>13}  {'Avg pair err':>13}")
log(f"  {'-'*72}")

for combo in sorted(broken_combos):
    d = combo_data[combo]
    pe = d['pair_errors']
    orphaned = num3 - d['n_well_paired']
    log(f"  {combo:>10}  {d['pi_err']:>10.4e}  {d['n_well_paired']:>12}/{num3}  "
        f"{orphaned:>9}  {np.max(pe):>13.4e}  {np.mean(pe):>13.4e}")

# How many frequencies each combination has, beside whether its spectrum pairs


def n_freq(combo, decimals):
    return len(np.unique(np.round(np.abs(combo_data[combo]['evals'].imag), decimals)))


pairs = [c for c in all_combos if combo_data[c]['n_well_paired'] == num3]
unpaired = [c for c in all_combos if c not in pairs]
log("\n  Distinct |frequencies| of all 36, at four / six decimals, zero counted:")
for title, group in (("the spectrum does not pair", unpaired), ("the spectrum pairs", pairs)):
    log(f"    {title} ({len(group)}):")
    for k in range(0, len(group), 5):
        log("      " + "   ".join(f"{c} {n_freq(c, 4):>2} / {n_freq(c, 6):>2}" for c in group[k:k + 5]))
more = [c for c in pairs if all(n_freq(c, x) > n_freq('XX+XY', x) for x in (4, 6))]
log(f"    {len(more)} of the {len(pairs)} whose spectrum pairs have more than XX+XY, whose spectrum does not: " + ", ".join(more))

# Which mode is farthest from a partner where the spectrum does not pair
farthest = [(np.argmax(combo_data[c]['pair_errors']), combo_data[c]) for c in unpaired]
steady = [d['pair_errors'][k] for k, d in farthest if abs(d['evals'][k].real) < 1e-8]
log(f"\n  In {len(steady)} of the {len(unpaired)} whose spectrum does not pair a steady state is farthest from a partner;"
    f" it misses by {min(steady):.3f} to {max(steady):.3f}.")

# The two ends of the spectrum: modes that stand still, and modes that fade at the full rate without turning
ends = {c: tuple(int(np.sum(np.abs(combo_data[c]['evals'] + x) < 1e-8)) for x in (0, 2 * Sg3)) for c in all_combos}
log("\n  Modes at rate 0 / at rate 2*Sg, neither turning:")
for title, group in (("the spectrum does not pair", unpaired), ("the spectrum pairs", pairs)):
    kinds = sorted({ends[c] for c in group})
    log(f"    {title} ({len(group)}): " + ", ".join(f"{a} / {b} x {sum(ends[c] == (a, b) for c in group)}" for a, b in kinds))

# Where the two bonds meet. The mirror of one bond wears a lit letter at each of its two sites: a product A B of letters
# in the XY plane that commutes with the bond (whole numbers, compared exactly). On the chain (0,1), (1,2) the middle site
# is the second of one bond and the first of the next.
LETTERS = {'X': sx, 'X+Y': sx + sy, 'Y': sy, 'X-Y': sx - sy}


def bond_mirrors(combo):
    h = build_H_combo_Nsite(2, [(0, 1)], combo)
    products = {(a, b): np.kron(LETTERS[a], LETTERS[b]) for a in LETTERS for b in LETTERS}
    return [ab for ab, U in products.items() if not (U @ h - h @ U).any()]


worn = {c: bond_mirrors(c) for c in all_combos}
serves = [c for c in all_combos if {a for a, _ in worn[c]} & {b for _, b in worn[c]}]
log("\n  The lit letters that the mirror of one bond can wear, first site | second site, where the spectrum does not pair:")
for k in range(0, len(unpaired), 3):
    log("      " + "   ".join(f"{c}: " + ", ".join(f"{a} | {b}" for a, b in worn[c]) for c in unpaired[k:k + 3]))
log(f"  Some letter can stand in both places, so that it serves the middle site, in {len(serves)} of the 36;"
    f" {'these are the ones whose spectrum pairs' if serves == pairs else 'NOT the ones whose spectrum pairs'}.")
turned = {}
for combo in all_combos:
    H_t = build_H_combo_Nsite(N3, [(0, 1), (2, 1)], combo)
    turned[combo] = np.max(check_eigenvalue_pairing(np.linalg.eigvals(build_L_vec(H_t, gamma, N3)), Sg3)[0])
log("  With the second bond turned round, (0,1) and (2,1), the middle site is the second of both: the spectrum does not pair")
log(f"  in {sum(e > 1e-6 for e in turned.values())} of the 36, largest miss {max(turned.values()):.1e}.")

# Detailed anatomy for one case (XX+XY)
ref_combo = broken_combos[0] if broken_combos else None
if ref_combo:
    d = combo_data[ref_combo]
    evals = d['evals']
    pe = d['pair_errors']

    log(f"\n  Detailed anatomy for {ref_combo}:")
    log(f"    Eigenvalues sorted by pairing error (worst first):")
    order = np.argsort(-pe)
    log(f"    {'#':>4}  {'Re(lam)':>10}  {'Im(lam)':>10}  {'Pair err':>10}  {'Status':>10}")
    for idx, k in enumerate(order[:16]):
        status = "ORPHAN" if pe[k] > 1e-6 else "paired"
        log(f"    {k:>4}  {np.real(evals[k]):>10.6f}  {np.imag(evals[k]):>10.6f}  "
            f"{pe[k]:>10.4e}  {status:>10}")

    # Where do orphans sit?
    orphan_mask = pe > 1e-6
    orphan_rates = -np.real(evals[orphan_mask])
    paired_rates = -np.real(evals[~orphan_mask])
    if len(orphan_rates) > 0:
        log(f"\n    Orphan decay rates: min={np.min(orphan_rates):.4f}, "
            f"max={np.max(orphan_rates):.4f}, mean={np.mean(orphan_rates):.4f}")
    if len(paired_rates) > 0:
        log(f"    Paired decay rates: min={np.min(paired_rates):.4f}, "
            f"max={np.max(paired_rates):.4f}, mean={np.mean(paired_rates):.4f}")
    log(f"    Center of palindrome: Sg = {Sg3:.4f}")

    log(f"\n    Level by level (decay rate in units of gamma, distance to the nearest partner):")
    level = np.round(-np.real(evals) / gamma, 1) + 0.0
    for r in np.unique(level):
        m = level == r
        log(f"      rate {r:.1f}: {m.sum():>2} modes, {pe[m].min():.1e} to {pe[m].max():.1e}, {(pe[m] < 1e-6).sum()} of them exact")
    exact = np.abs(evals[:, None] + evals[None, :] + 2 * Sg3) < 1e-6
    own = int(exact[linear_sum_assignment(~exact)].sum())
    log(f"    Modes with an exact partner: {(pe < 1e-6).sum()} counted by nearest partner, {own} when no partner serves two.")
    near = np.abs(evals[:, None] + evals[None, :] + 2 * Sg3) < 0.02 * 2 * Sg3
    own = int(near[linear_sum_assignment(~near)].sum())
    log(f"    Modes with a partner within 2% of the sum: {(pe < 0.02 * 2 * Sg3).sum()} by nearest partner, {own} when no partner serves two.")
    miss, many = np.unique(np.round(100 * pe[orphan_mask] / (2 * Sg3), 2), return_counts=True)
    log(f"    The {orphan_mask.sum()} orphans miss the palindromic sum, each with its nearest partner, by (in % of it, x modes):")
    log("      " + ", ".join(f"{v:.2f} x {n}" for v, n in zip(miss, many)))


# ################################################################
# SECTION 2: Structure in the Error
# ################################################################
log()
log("=" * 90)
log("SECTION 2: Structure in the Error")
log("=" * 90)

log(f"\n  2a. Error scaling in gamma (max pairing error over ALL modes, incl. steady):")
log(f"  {'Combo':>10}  {'g=0.001':>10}  {'g=0.01':>10}  {'g=0.05':>10}  "
    f"{'err/g(0.001)':>13}  {'err/g(0.01)':>13}  {'err/g(0.05)':>13}  {'exponent':>9}")
log(f"  {'-'*90}")

gamma_test = [0.001, 0.01, 0.05]
for combo in sorted(broken_combos)[:8]:  # First 8 for brevity
    errs = []
    coeffs = []
    t1, t2 = combo.split('+')
    for g in gamma_test:
        Sg_t = N3 * g
        H_t = build_H_combo_Nsite(N3, bonds3, combo)
        L_t = build_L_vec(H_t, g, N3)
        ev_t = np.linalg.eigvals(L_t)
        pe_t, _, _ = check_eigenvalue_pairing(ev_t, Sg_t)
        err = np.max(pe_t)
        errs.append(err)
        coeffs.append(err / g if g > 0 else 0)
    slope = np.polyfit(np.log(gamma_test), np.log(errs), 1)[0]
    log(f"  {combo:>10}  {errs[0]:>10.2e}  {errs[1]:>10.2e}  {errs[2]:>10.2e}  "
        f"{coeffs[0]:>13.2f}  {coeffs[1]:>13.2f}  {coeffs[2]:>13.2f}  {slope:>9.3f}")



def misses(combo, g):
    """Fastest rate, largest miss of a steady state, largest miss of a mode that decays, at light g."""
    ev = np.linalg.eigvals(build_L_vec(build_H_combo_Nsite(N3, bonds3, combo), g, N3))
    miss, _, _ = check_eigenvalue_pairing(ev, N3 * g)
    still = -ev.real < 1e-8
    return np.max(-ev.real), np.max(miss[still]), np.max(miss[~still])


log(f"\n  The largest miss over the full spectrum is that of the steady states, which would need")
log(f"  a partner at 2*Sg = 6g. In weak light it is LINEAR in gamma (fitted exponent ~1). The modes")
log(f"  that decay, for {ref_combo} (this second metric is the one of simulations/mirror/non_heisenberg_deep.py,")
log(f"  Section 6, see NON_HEISENBERG_PALINDROME.md):")
log(f"  {'g':>7}  {'fastest rate/g':>15}  {'steady states/g':>16}  {'decaying modes/g^2':>19}")
for g in (0.001, 0.01, 0.05, 0.2, 0.5):
    fast, still, moving = misses(ref_combo, g)
    log(f"  {g:>7.3f}  {fast / g:>15.4f}  {still / g:>16.4f}  {moving / g ** 2:>19.4f}")
order = [np.log(misses(c, 0.01)[2] / misses(c, 0.001)[2]) / np.log(10) for c in unpaired]
log(f"  In {sum(x > 1.9 for x in order)} of the {len(unpaired)} whose spectrum does not pair the decaying modes miss in second order,"
    f" in {sum(x < 1.1 for x in order)} in first order.")

# 2b. Error spectrum: per-pair errors vs decay rate
log(f"\n  2b. Error spectrum for {ref_combo} (per-pair error vs decay rate):")
if ref_combo:
    d = combo_data[ref_combo]
    evals = d['evals']
    pe = d['pair_errors']
    rates = -np.real(evals)
    order = np.argsort(rates)
    log(f"    {'Rate':>8}  {'Pair err':>10}  {'|Im|':>8}  {'Level':>6}")
    for k in order[::4]:  # Every 4th for brevity
        level = "LOW" if pe[k] < 1e-6 else "MED" if pe[k] < 1e-3 else "HIGH"
        log(f"    {rates[k]:>8.4f}  {pe[k]:>10.4e}  {abs(np.imag(evals[k])):>8.4f}  {level:>6}")

    # Are errors concentrated at specific rates?
    high_err_rates = rates[pe > 1e-4]
    low_err_rates = rates[pe < 1e-6]
    if len(high_err_rates) > 0 and len(low_err_rates) > 0:
        log(f"\n    High-error modes: mean rate = {np.mean(high_err_rates):.4f}")
        log(f"    Low-error modes: mean rate = {np.mean(low_err_rates):.4f}")
        log(f"    Center: {Sg3:.4f}")


# ################################################################
# SECTION 3: New Symmetries After the Break
# ################################################################
log()
log("=" * 90)
log("SECTION 3: New Symmetries After the Break")
log("=" * 90)

if ref_combo:
    d = combo_data[ref_combo]
    E = d['E']  # Palindrome error matrix

    log(f"\n  3a. Palindrome error matrix E for {ref_combo}:")
    log(f"      E = Pi L Pi^{{-1}} + L + 2Sg I")
    log(f"      ||E||_F = {np.linalg.norm(E):.6f}")
    log(f"      ||E||_max = {np.max(np.abs(E)):.6f}")
    E_rank = int(np.sum(np.linalg.svd(E, compute_uv=False) > 1e-10))
    log(f"      rank(E) = {E_rank} (out of {num3})")

    # 3b. Check for alternative pairing constants
    log(f"\n  3b. Alternative pairings for {ref_combo}:")
    evals = d['evals']
    # For each pair of eigenvalues, compute sum
    sums = np.array([evals[i] + evals[j] for i in range(num3) for j in range(i + 1, num3)])

    # Find clusters: histogram the real parts of the sums
    sums_arr = sums.real
    target_sum = -2 * Sg3  # standard palindromic sum
    near_target = np.sum(np.abs(sums_arr - target_sum) < 0.01)
    near_whole, on_target = (np.sum(np.abs(sums - target_sum) < x) for x in (0.01, 1e-6))
    log(f"      Standard palindromic sum = {target_sum:.4f}")
    log(f"      Pairs with sum within 0.01 of {target_sum:.4f}: {near_target}/{len(sums_arr)} by the real parts, {near_whole} with the frequencies;")
    log(f"      within 1e-6, with the frequencies: {on_target}")

    # Find other common sums
    bins = np.linspace(np.min(sums_arr) - 0.05, np.max(sums_arr) + 0.05, 100)
    hist, bin_edges = np.histogram(sums_arr, bins=bins)
    top_bins = np.argsort(hist)[-5:]
    log(f"      Top 5 sum clusters of the real parts (one bin of the histogram each):")
    for b in sorted(top_bins, key=lambda x: -hist[x]):
        inside = sums_arr[(sums_arr >= bin_edges[b]) & (sums_arr <= bin_edges[b + 1])]
        log(f"        {hist[b]} pairs, sums from {inside.min():+.6f} to {inside.max():+.6f}")

    # 3c. Partial palindrome: which blocks of L are still palindromic?
    log(f"\n  3c. Partial palindrome analysis:")
    # Decompose E by XY-weight sectors
    for w in range(N3 + 1):
        indices = [a for a, idx in enumerate(all_idx3) if xy_weight(idx) == w]
        E_block = E[np.ix_(indices, indices)]
        norm_block = np.linalg.norm(E_block)
        log(f"      XY-weight {w} block ({len(indices)}x{len(indices)}): ||E|| = {norm_block:.6e}")

    # Cross-weight blocks
    for w1 in range(N3 + 1):
        for w2 in range(w1 + 1, N3 + 1):
            idx1 = [a for a, idx in enumerate(all_idx3) if xy_weight(idx) == w1]
            idx2 = [a for a, idx in enumerate(all_idx3) if xy_weight(idx) == w2]
            E_cross = E[np.ix_(idx1, idx2)]
            norm_cross = np.linalg.norm(E_cross)
            if norm_cross > 1e-10:
                log(f"      w={w1} <-> w={w2} block: ||E|| = {norm_cross:.6e}")

    # E is what one fixed Pi leaves over. It does not say whether the spectrum pairs.
    twins = [c for c in all_combos if c != ref_combo and np.max(np.abs(combo_data[c]['E'] - E)) < 1e-12]
    log(f"      The same E, entry by entry: " + ", ".join(f"{c} ({'pairs' if c in pairs else 'does not pair'})" for c in twins))
    log(f"      E is not zero in {sum(np.max(np.abs(combo_data[c]['E'])) > 1e-10 for c in pairs)} of the {len(pairs)} whose spectrum pairs.")
    of_weight = [[a for a, idx in enumerate(all_idx3) if xy_weight(idx) == w] for w in range(N3 + 1)]
    zero_inside = {c: [np.linalg.norm(combo_data[c]['E'][np.ix_(k, k)]) < 1e-10 for k in of_weight] for c in all_combos}
    zero_at_ends = sum(z[0] and z[N3] for z in zero_inside.values())
    zero_everywhere = [c for c, z in zero_inside.items() if all(z)]
    log(f"      Inside XY-weight 0 and {N3} E is zero for {zero_at_ends} of the {len(all_combos)} combinations. Inside all four weights it is zero")
    log(f"      for {len(zero_everywhere)}, of which {sum(c in unpaired for c in zero_everywhere)} do not pair.")


# ################################################################
# SECTION 4: The Bifurcation Point
# ################################################################
log()
log("=" * 90)
log("SECTION 4: The Bifurcation Point")
log("=" * 90)

log(f"\n  H(alpha) = terms_on_bond(0,1) + alpha * terms_on_bond(1,2)")
log(f"  alpha=0: single bond (always palindromic)")
log(f"  alpha=1: full chain (may break)")

n_alpha = 50
alphas = np.linspace(0, 1, n_alpha + 1)

# Test a few representative broken combos
test_combos = sorted(broken_combos)[:4] if len(broken_combos) >= 4 else sorted(broken_combos)

for combo in test_combos:
    t1, t2 = combo.split('+')
    log(f"\n  {combo}:")
    log(f"    {'alpha':>7}  {'Max pair err':>13}  {'Well-paired':>12}  {'Orphaned':>9}")
    log(f"    {'-'*45}")

    errors_vs_alpha = []
    orphans_vs_alpha = []

    for alpha in alphas:
        # Build H with bond weights
        H_a = build_H_combo_Nsite_weighted(N3, bonds3, combo, [1.0, alpha])
        L_a = build_L_vec(H_a, gamma, N3)
        ev_a = np.linalg.eigvals(L_a)
        pe_a, _, n_wp = check_eigenvalue_pairing(ev_a, Sg3)
        max_err = np.max(pe_a)
        n_orphan = num3 - n_wp

        errors_vs_alpha.append(max_err)
        orphans_vs_alpha.append(n_orphan)

        if alpha in [0, 0.1, 0.2, 0.5, 0.8, 1.0] or abs(alpha - round(alpha, 1)) < 0.005:
            log(f"    {alpha:>7.2f}  {max_err:>13.4e}  {n_wp:>12}/{num3}  {n_orphan:>9}")

    # Analyze onset
    errs = np.array(errors_vs_alpha)
    first_break = np.argmax(errs > 1e-8)
    if errs[first_break] > 1e-8:
        alpha_c = alphas[first_break]
        log(f"\n    First step of this grid with an error above 1e-8: alpha = {alpha_c:.2f}")
    else:
        log(f"\n    No break detected (palindrome holds for all alpha)")

# Where the second bond is as weak as the light, between the steps of the grid above
log(f"\n  {test_combos[0]}, second bond about as strong as the light (gamma = {gamma}):")
log(f"    {'alpha':>7}  {'Max pair err':>13}  {'Well-paired':>12}  {'Orphaned':>9}  {'Only decay':>10}")
only_decay = {}
for alpha in (0.001, 0.005, 0.01, 0.02, 0.024, 0.025, 0.026, 0.04, 0.049, 0.05, 0.051, 0.06, 0.08):
    H_a = build_H_combo_Nsite_weighted(N3, bonds3, test_combos[0], [1.0, alpha])
    ev_a = np.linalg.eigvals(build_L_vec(H_a, gamma, N3))
    pe_a, _, n_wp = check_eigenvalue_pairing(ev_a, Sg3)
    only_decay[alpha] = int(np.sum(np.abs(ev_a.imag) < 1e-6))
    log(f"    {alpha:>7.3f}  {np.max(pe_a):>13.4e}  {n_wp:>12}/{num3}  {num3 - n_wp:>9}  {only_decay[alpha]:>10}")
    if alpha == 0.051:     # just past the peak: the modes that have begun to oscillate are the slow ones
        slow = ev_a[(np.abs(ev_a.imag) > 1e-6) & (np.abs(ev_a.imag) < gamma / 2)]
        slow_rates = sorted({round(float(-z.real) / gamma, 1) for z in slow})
log(f"    Of the {only_decay[0.049]} modes that only decay below alpha = gamma, {only_decay[0.049] - only_decay[0.051]} meet in pairs there,")
log(f"    near the rates {' and '.join(f'{r:g} gamma' for r in slow_rates)}, and begin to oscillate; there the error has a sharp peak.")
log("    A much lower one stands at alpha = gamma/2.")

# 4b. Check for new pairings at alpha=1
log(f"\n  4b. New pairings at alpha=1 (V-effect test):")


def paired_about(modes, c, tol=1e-6):
    """Disjoint pairs of modes whose sum is c. Equal modes are many, but each serves one pair."""
    left, found = list(modes), []
    while len(left) > 1:
        e = left.pop()
        k = int(np.argmin(np.abs(np.array(left) + e - c)))
        if abs(left[k] + e - c) < tol:
            found.append((e, left.pop(k)))
    return found


other_constant = {}
for combo in test_combos[:2]:
    d = combo_data[combo]
    evals = d['evals']
    pe = d['pair_errors']
    orphan_mask = pe > 1e-4

    if np.sum(orphan_mask) == 0:
        log(f"    {combo}: no orphans, palindrome intact.")
        continue

    orphan_evals = evals[orphan_mask]
    log(f"\n    {combo}: {len(orphan_evals)} eigenvalues without a partner within 1e-4")

    # Do orphans pair among themselves, about another constant? It would have to be the sum of two of them: each is tried
    n_orph = len(orphan_evals)
    sums = np.unique(np.round([orphan_evals[i] + orphan_evals[j] for i in range(n_orph) for j in range(i + 1, n_orph)], 6))
    paired = [paired_about(orphan_evals, c) for c in sums]
    most = max(len(p) for p in paired)
    best = [k for k, p in enumerate(paired) if len(p) == most]
    trivial = all(abs(a - b.conjugate()) < 1e-6 for k in best for a, b in paired[k])
    other_constant[combo] = (2 * most, n_orph, trivial)
    log(f"    Standard palindromic sum: {-2*Sg3:.4f}. Sums of two of the {n_orph}, each tried as another constant: {len(sums)}")
    log(f"    The most that one of them pairs: {2 * most} of the {n_orph}, at " + " and at ".join(f"{sums[k].real:.4f}" for k in best)
        + (", each mode with its own complex conjugate" if trivial else ""))
    if trivial:
        log(f"    Two conjugate modes always add up to twice their real part, so that is no other mirror.")


# ################################################################
# SECTION 5: Broken vs Unbroken Comparison
# ################################################################
log()
log("=" * 90)
log("SECTION 5: Broken vs Unbroken Comparison")
log("=" * 90)

combo_broken = broken_combos[0] if broken_combos else 'XX+XY'
combo_unbroken = 'XX+YY'  # Heisenberg-like, always palindromic

for label, combo in [("BROKEN", combo_broken), ("UNBROKEN", combo_unbroken)]:
    log(f"\n  {label}: {combo}")

    H_c = build_H_combo_Nsite(N3, bonds3, combo)
    L_c = build_L_vec(H_c, gamma, N3)
    evals_c = np.linalg.eigvals(L_c)

    rates = -np.real(evals_c)
    freqs = np.imag(evals_c)

    log(f"    Eigenvalues: {len(evals_c)}")
    log(f"    Decay rates: min={np.min(rates):.6f}, max={np.max(rates):.6f}, "
        f"mean={np.mean(rates):.6f}")
    log(f"    Frequencies: min={np.min(np.abs(freqs)):.4f}, max={np.max(np.abs(freqs)):.4f}")

    # Count distinct rates and frequencies
    unique_rates = len(np.unique(np.round(rates, 4)))
    unique_freqs = len(np.unique(np.round(np.abs(freqs), 4)))
    log(f"    Distinct rates: {unique_rates}")
    log(f"    Distinct |frequencies|: {unique_freqs} (four decimals, zero counted)")

    # Steady states (rate ~ 0)
    n_steady = int(np.sum(np.abs(rates) < 1e-8))
    log(f"    Steady states: {n_steady}")

    # Longest-lived non-steady mode
    non_steady_rates = rates[np.abs(rates) > 1e-8]
    if len(non_steady_rates) > 0:
        slowest = np.min(non_steady_rates)
        log(f"    Slowest non-steady rate: {slowest:.6f} (T_half = {np.log(2)/slowest:.2f})")

    # Rate distribution (quartiles)
    q = np.percentile(rates, [25, 50, 75])
    log(f"    Rate quartiles: Q1={q[0]:.4f}, Q2={q[1]:.4f}, Q3={q[2]:.4f}")

    # Palindrome quality
    pe_c, _, n_wp = check_eigenvalue_pairing(evals_c, Sg3)
    log(f"    Palindrome: {n_wp}/{len(evals_c)} well-paired (max err = {np.max(pe_c):.4e})")

# Side-by-side summary
log(f"\n  Side-by-side summary:")
log(f"  {'Property':>25}  {'Broken':>12}  {'Unbroken':>12}")
log(f"  {'-'*52}")
for label, combo in [("Broken", combo_broken), ("Unbroken", combo_unbroken)]:
    H_c = build_H_combo_Nsite(N3, bonds3, combo)
    L_c = build_L_vec(H_c, gamma, N3)
    evals_c = np.linalg.eigvals(L_c)
    rates = -np.real(evals_c)
    freqs = np.imag(evals_c)
    pe_c, _, n_wp = check_eigenvalue_pairing(evals_c, Sg3)
    if label == "Broken":
        br = {'rates': rates, 'freqs': freqs, 'n_wp': n_wp, 'max_pe': np.max(pe_c),
              'n_freq': len(np.unique(np.round(np.abs(freqs), 3)))}
    else:
        ub = {'rates': rates, 'freqs': freqs, 'n_wp': n_wp, 'max_pe': np.max(pe_c),
              'n_freq': len(np.unique(np.round(np.abs(freqs), 3)))}

log(f"  {'Well-paired':>25}  {br['n_wp']:>12}  {ub['n_wp']:>12}")
log(f"  {'Max pair error':>25}  {br['max_pe']:>12.4e}  {ub['max_pe']:>12.4e}")
log(f"  {'Distinct |freq|':>25}  {br['n_freq']:>12}  {ub['n_freq']:>12}  (three decimals, zero counted)")
log(f"  {'Rate range':>25}  {np.ptp(br['rates']):>12.4f}  {np.ptp(ub['rates']):>12.4f}")


# ################################################################
# SECTION 6: The Rank Threshold
# ################################################################
log()
log("=" * 90)
log("SECTION 6: The Rank Threshold")
log("=" * 90)

# Compute N=2 Choi rank for all 36 combos
log(f"\n  Computing N=2 Choi rank and N=3 palindrome status for all 36 combos...")

N2 = 2
all_idx2, pmats2, d2 = build_pauli_basis(N2)
num2 = 4 ** N2
Sg2 = N2 * gamma
V2 = build_V(pmats2, d2)
L_D_diag2 = np.array([-2 * gamma * xy_weight(idx) for idx in all_idx2])

# Build L_H for single terms at N=2
L_H_single2 = {}
for label in H_LABELS:
    ops = [I2] * N2
    ops[0] = PM[label[0]]
    ops[1] = PM[label[1]]
    H_t = ops[0]
    for o in ops[1:]:
        H_t = np.kron(H_t, o)
    L_H_single2[label] = build_L_H_pauli(N2, H_t, all_idx2, pmats2, d2)

log(f"\n  {'Combo':>10}  {'N2 rank':>8}  {'N3 per-site Pi':>15}  {'N3 Pi err':>10}  {'N3 spectrum':>15}")
log(f"  {'-'*62}")

rank_threshold_data = []

for combo in all_combos:
    t1, t2 = combo.split('+')

    # N=2 Choi rank
    L_H2 = L_H_single2[t1] + L_H_single2[t2]
    L_full2 = L_H2.copy()
    for a in range(num2):
        L_full2[a, a] += L_D_diag2[a]
    Pi2, n_p2 = construct_Pi_eigvec(L_full2, Sg2, num2)
    if Pi2 is not None:
        rank2 = choi_rank_N2(Pi2, V2, d2)
    else:
        rank2 = -1

    # N=3 status
    cd = combo_data[combo]
    is_broken = cd['is_broken']
    pi_err3 = cd['pi_err']

    unlike = combo in unpaired
    log(f"  {combo:>10}  {rank2:>8}  {'fails' if is_broken else 'holds':>15}  "
        f"{pi_err3:>10.2e}  {'does not pair' if unlike else 'pairs':>15}")
    rank_threshold_data.append((combo, rank2, unlike))

# Does the rank tell which spectra pair at N=3?
ranks_pair = {r for _, r, unlike in rank_threshold_data if not unlike}
ranks_not = {r for _, r, unlike in rank_threshold_data if unlike}
both = sorted(ranks_pair & ranks_not)
rank_of = {c: r for c, r, _ in rank_threshold_data}
log(f"\n    Ranks where the N=3 spectrum pairs: {sorted(ranks_pair)}")
log(f"    Ranks where it does not:            {sorted(ranks_not)}")
log(f"    On both sides:                      {both}")
log(f"    The rank is that of the one Pi this construction returns, put together from the eigenvectors the")
log(f"    solver hands over. XX+XY and XX+YX are one two-site system with its sites swapped; here they have"
    f" {rank_of['XX+XY']} and {rank_of['XX+YX']}.")


# ################################################################
# SUMMARY
# ################################################################
log()
log("=" * 90)
log("SUMMARY")
log("=" * 90)

n_broken = len(broken_combos)
log(f"""
  SECTION 1: Anatomy of the Break
    {n_broken}/36 combos break at N=3 (per-site Pi fails); the spectrum of {len(unpaired)} does not pair.
    There the breaking is widespread (not localized to a few modes), and a steady state misses the most.

  SECTION 2: Error Structure
    In weak light the steady states miss their partner by a first order in gamma, 2g for XX+XY,
    and the modes of XX+XY that decay by ~1.31 g^2 at most.

  SECTION 3: New Symmetries
    The palindrome error matrix E is zero inside XY-weight 0 and 3 for {zero_at_ends} of the {len(all_combos)} combinations, paired or not
    (docs/proofs/PROOF_ZERO_IMMUNITY.md); for XX+XY it is not zero inside 1 and 2.
    No other constant pairs its {other_constant['XX+XY'][1]} modes that miss by more than 1e-4: the most that one takes is {other_constant['XX+XY'][0]}{", modes with their own conjugates" if other_constant['XX+XY'][2] else ""}.

  SECTION 4: Bifurcation
    For XX+XY there is no threshold in alpha: the error starts with the second bond.

  SECTION 5: Broken vs Unbroken
    One broken and one unbroken combination, on the same two bonds: the broken
    one has more distinct frequencies. The break is not what brings them:
    {len(more)} of the {len(pairs)} combinations whose spectrum pairs have more still (Section 1).

  SECTION 6: Rank Threshold
    The Choi rank of the one Pi that this construction returns at N=2 {'does not tell' if both else 'tells'} which spectra
    pair at N=3{': equal ranks stand on both sides' if both else ''}.
""")

log("=" * 90)
log(f"COMPLETE -- {datetime.now()}")
log("=" * 90)

f.close()
print(f"\n>>> Results written to {OUT}")
