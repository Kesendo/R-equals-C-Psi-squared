#!/usr/bin/env python3
"""The bilinears of the multi-lens tour: which of them conserve the excitation number, and how many
stationary modes they leave.

reflections/ON_HOW_THE_CARRIER_SHOWS_ITSELF.md reports Σ ln α for six two-letter Hamiltonians
(simulations/multi_lens_ptf_carrier.py): IY+YI −6.91, YZ+ZY −5.58, XZ+XZ −0.52, XY+YX −0.018, XZ+ZX +0.018.

PROTOCOL of the tour: the bilinear REPLACES XX+YY at full strength J = 1; N = 3 chain, |+−+⟩, γ_deph = 0.1
plus amplitude damping γ_T1 = 0.01, t ∈ [0, 8], α sought between 0.1 and 10. −6.91 is 3·ln(0.1): all three
α sit at the lower end of that range, so it is no sum. And −0.52 is a missed best α: searched over the
whole range the middle site fits at 1.00, not at 1.83, and the sum is −1.13. The other four stand.

  Phase 1  algebra of each bilinear V: its steps ΔN, [V, N̂], the parity [V, (−1)^N̂], the Klein cells,
           a spin-flip frame in which V alone conserves the number, and the F87 verdict.
  Phase 2  stationary modes of the Liouvillian: as a perturbation 0.1·V of the XY chain (N = 5), as the
           whole Hamiltonian (N = 4), and in the tour's own setting (N = 3).
  Phase 4  the tour's sums, reproduced; 4b the same from other starts.

RESULT. No bilinear of the five conserves the excitation number. As a perturbation four of them
leave one stationary mode of the six, XY+YX (which changes the number by two) leaves two; either way every site's
purity then ends at ½ (simulations/ptf_final_canvas.py), and from a start that ends elsewhere no
rescaling of time can follow. As the whole Hamiltonian XY+YX keeps all N+1 modes: flipping every
second spin turns it into a chain that conserves the number. |+−+⟩ has ⟨n⟩ = N/2, so up to the weak
damping its purities head for ½ under every one of them, and the count does not explain the tour's
list of small and large sums. All five F87 verdicts are 'soft'.

Read in experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md.

Run: python "simulations/ptf_carrier_seam_retrodiction.py"
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent))
import framework as fw                              # noqa: E402
import ptf_transverse_field_pi_break as ptf         # noqa: E402  the chain
import multi_lens_ptf_carrier as mlt               # noqa: E402  the reflection's source

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

EPS = 0.10          # canonical perturbative strength (reflection states none; tour is replacement)
GAMMA_C = 0.05      # canonical PTF γ
N_C = 5             # canonical N (baseline stationary count = N+1 = 6)
STAT_TOL = 1e-10

# The tour's cases (verbatim from multi_lens_ptf_carrier.py) and its captured
# verdicts (simulations/results/_multi_lens_ptf_carrier.txt, 2026-05-16).
CASES = [
    ('XY+YX', [('X', 'Y'), ('Y', 'X')]),
    ('IY+YI', [('I', 'Y'), ('Y', 'I')]),
    ('YZ+ZY', [('Y', 'Z'), ('Z', 'Y')]),
    ('XZ+ZX', [('X', 'Z'), ('Z', 'X')]),
    ('XZ+XZ', [('X', 'Z'), ('X', 'Z')]),
]
TOUR_CAPTURED = {   # case -> (Sigma_ln_alpha, max_RMSE, verdict in the reflection)
    'XY+YX': (-0.0184, 0.0434, 'holds'),
    'IY+YI': (-6.9077, 0.0893, 'breaks (α all pinned at 0.1 bound)'),
    'YZ+ZY': (-5.5786, 0.0490, 'breaks'),
    'XZ+ZX': (+0.0176, 0.0428, 'holds'),
    'XZ+XZ': (-0.5213, 0.0949, 'breaks (small, spatially asymmetric)'),
}

LETTER_KLEIN = {'I': (0, 0), 'X': (1, 0), 'Y': (1, 1), 'Z': (0, 1)}


# ---------------------------------------------------------------------------
# Algebra lens helpers
# ---------------------------------------------------------------------------
def number_op_diag(N):
    """Diagonal of N̂ = Σ_l (I − Z_l)/2 in the computational basis = popcount."""
    idx = np.arange(2 ** N, dtype=np.uint64)
    pop = np.zeros(2 ** N, dtype=int)
    for b in range(N):
        pop += ((idx >> np.uint64(b)) & np.uint64(1)).astype(int)
    return pop


def delta_n_weights(V, N):
    """Frobenius weight of V per |ΔN| sector difference. Returns dict |k| -> share."""
    pop = number_op_diag(N)
    dk = pop[:, None] - pop[None, :]
    tot = float(np.sum(np.abs(V) ** 2))
    out = {}
    for k in range(0, N + 1):
        mask = (np.abs(dk) == k)
        w = float(np.sum(np.abs(V[mask]) ** 2))
        if w > 1e-24 * max(tot, 1.0):
            out[k] = w / tot
    return out


def comm_norm_with_diag(V, diag):
    """‖[V, D]‖_F for diagonal D given as a vector."""
    return float(np.linalg.norm(V * (diag[None, :] - diag[:, None])))


def klein_of_term(term):
    a = sum(LETTER_KLEIN[l][0] for l in term) % 2
    b = sum(LETTER_KLEIN[l][1] for l in term) % 2
    ypar = sum(1 for l in term if l == 'Y') % 2
    return a, b, ypar


def flip_scan(H, N, letter='X'):
    """Hidden-U(1) scan: does conjugation by a product of single-site X (or Y)
    flips restore [H', N̂] = 0?  X/Y flips exchange σ+ ↔ σ- locally; conjugation
    by the flip pattern `mask` permutes basis indices i -> i XOR mask (Y adds
    phases (-1)^... which cancel in |H'| sector masks; we conjugate exactly).
    Returns (best_mask, best_comm_norm)."""
    pop = number_op_diag(N)
    d = 2 ** N
    best = (None, np.inf)
    for mask in range(d):
        if letter == 'X':
            perm = np.arange(d) ^ mask
            Hp = H[np.ix_(perm, perm)]
        else:  # Y flips: Y|0>=i|1>, Y|1>=-i|0>  -> phase (-1)^(bits set in i&mask)
            perm = np.arange(d) ^ mask
            ph = np.array([(-1) ** bin(i & mask).count('1') for i in range(d)],
                          dtype=complex)
            Hp = (ph[:, None] * H[np.ix_(perm, perm)] * ph[None, :].conj())
        c = comm_norm_with_diag(Hp, pop.astype(float))
        if c < best[1]:
            best = (mask, c)
        if c < 1e-12:
            return mask, c
    return best


def stationary_count(L, tol=STAT_TOL, n_report=8):
    """Count eigenvalues of L with |λ| < tol; also return smallest |λ|s."""
    ev = np.linalg.eigvals(L)
    mags = np.sort(np.abs(ev))
    return int(np.sum(mags < tol)), mags[:n_report]


def build_V(N, terms, bonds=None):
    """V = Σ_bonds Σ_terms σσ at unit coefficient (the tour's convention)."""
    if bonds is None:
        bonds = [(i, i + 1) for i in range(N - 1)]
    return fw._build_bilinear(N, bonds, [(t[0], t[1], 1.0) for t in terms])


# ---------------------------------------------------------------------------
# Phase 1: algebra lenses
# ---------------------------------------------------------------------------
def phase1():
    print("=" * 96)
    print("PHASE 1  Predictor lenses (pure algebra, V = Σ_bonds term1+term2 at unit coeff, N=5 chain)")
    print("=" * 96)
    pop = number_op_diag(N_C).astype(float)
    par = (-1.0) ** pop
    chain4 = fw.ChainSystem(N=4, gamma_0=GAMMA_C, H_type='xy')

    sigma_reading = {
        'XY+YX': 'XY+YX = −2i(σ⁺σ⁺ − σ⁻σ⁻): pure ΔN = ±2',
        'IY+YI': 'IY+YI = Y_i + Y_j = −i(σ⁺−σ⁻)_i − i(σ⁺−σ⁻)_j: pure ΔN = ±1 (a Y-FIELD, no coupling)',
        'YZ+ZY': 'YZ+ZY = −i(σ⁺−σ⁻)_i Z_j + Z_i(−i)(σ⁺−σ⁻)_j: pure ΔN = ±1',
        'XZ+ZX': 'XZ+ZX = (σ⁺+σ⁻)_i Z_j + Z_i(σ⁺+σ⁻)_j: pure ΔN = ±1',
        'XZ+XZ': 'XZ+XZ = 2·X_i Z_j (directional): pure ΔN = ±1',
    }

    results = {}
    hdr = (f"  {'case':<8s} {'ΔN weights':<22s} {'‖[V,N̂]‖':>10s} {'‖[V,P̂]‖':>10s} "
           f"{'Klein(term1,term2)':<22s} {'homog':>6s} {'y_par':>6s} {'F87':>7s} "
           f"{'X-flip frame':>14s}")
    print(hdr)
    print('  ' + '-' * (len(hdr) - 2))
    for label, terms in CASES:
        V = build_V(N_C, terms)
        w = delta_n_weights(V, N_C)
        cN = comm_norm_with_diag(V, pop)
        cP = comm_norm_with_diag(V, par)   # diag of parity; [V,P] in same diag form
        kl = [klein_of_term(t) for t in terms]
        homog = (kl[0][:2] == kl[1][:2])
        ypars = {k[2] for k in kl}
        try:
            f87 = fw.classify_pauli_pair(chain4, terms)
        except Exception as e:  # 'I' letters etc.
            f87 = f"n/a({type(e).__name__})"
        # hidden-U(1): X-flip scan on the REPLACEMENT chain H = V (tour reading)
        mask, cbest = flip_scan(V, N_C, 'X')
        if cbest > 1e-12:
            masky, cbesty = flip_scan(V, N_C, 'Y')
            if cbesty < cbest:
                mask, cbest = masky, cbesty
        frame = (f"mask={mask:05b}" if cbest < 1e-12 else "none")
        wstr = ', '.join(f"|ΔN|={k}:{v:.3f}" for k, v in sorted(w.items()))
        print(f"  {label:<8s} {wstr:<22s} {cN:>10.3e} {cP:>10.3e} "
              f"{str(kl[0][:2]) + ',' + str(kl[1][:2]):<22s} {str(homog):>6s} "
              f"{str(sorted(ypars)):>6s} {str(f87):>7s} {frame:>14s}")
        results[label] = dict(dN=w, commN=cN, commP=cP, klein=kl, homog=homog,
                              f87=f87, flip=(mask, cbest))
        print(f"           σ±: {sigma_reading[label]}")
    print()
    print("  NOTE the F87 column is the spectral-palindrome trichotomy, a different axis from")
    print("  the excitation number. Klein cells: Z=(0,1), X=(1,0), Y=(1,1).")
    print("  'X-flip frame' = sublattice-flip mask restoring [H, N̂]=0 for the REPLACEMENT chain")
    print("  H = V alone (the tour's reading); 'none' = no such frame in the X/Y-flip family.")
    print()
    return results


# ---------------------------------------------------------------------------
# Phase 2: stationary-mode counts
# ---------------------------------------------------------------------------
def phase2():
    print("=" * 96)
    print(f"PHASE 2  Stationary modes |λ| < {STAT_TOL:g} of the Liouvillian")
    print("=" * 96)
    out = {'pert': {}, 'repl3_t1': {}, 'repl3': {}, 'repl4': {}}

    # --- (a) canonical perturbative, N = 5, γ = 0.05, no T1 ---
    print(f"  (a) CANONICAL perturbative: N={N_C}, uniform XY (J/2)(XX+YY), γ={GAMMA_C}, "
          f"H_B = H_A + {EPS}·V, no T1")
    H_A = ptf.build_H_xy(N_C, [1.0] * (N_C - 1))
    gl = [GAMMA_C] * N_C
    t0 = time.time()
    n0, m0 = stationary_count(fw.lindbladian_z_dephasing(H_A, gl))
    print(f"      baseline           : {n0} stationary   smallest |λ|: "
          + ' '.join(f"{x:.1e}" for x in m0))
    assert n0 == N_C + 1, f"baseline stationary count {n0} != {N_C + 1}"
    Jd = [1.0] * (N_C - 1)
    Jd[0] += EPS
    nJ, mJ = stationary_count(fw.lindbladian_z_dephasing(ptf.build_H_xy(N_C, Jd), gl))
    print(f"      J-defect control   : {nJ} stationary   smallest |λ|: "
          + ' '.join(f"{x:.1e}" for x in mJ))
    out['pert']['J-defect'] = nJ
    for label, terms in CASES:
        V = build_V(N_C, terms)
        n, m = stationary_count(fw.lindbladian_z_dephasing(H_A + EPS * V, gl))
        out['pert'][label] = n
        print(f"      +{EPS}·({label:<7s})    : {n} stationary   smallest |λ|: "
              + ' '.join(f"{x:.1e}" for x in m))
    print(f"      [wall {time.time() - t0:.0f} s]")
    print()

    # --- (b) replacement chains, N = 4, γ = 0.05, no T1 (size-robust, no tour T1) ---
    print(f"  (b) REPLACEMENT chains H = V at J=1 (tour reading), N=4, γ={GAMMA_C}, no T1 "
          f"(baseline count would be 5)")
    gl4 = [GAMMA_C] * 4
    H_xy4 = build_V(4, [('X', 'X'), ('Y', 'Y')])
    n, m = stationary_count(fw.lindbladian_z_dephasing(H_xy4, gl4))
    print(f"      XX+YY (baseline)   : {n} stationary")
    for label, terms in CASES:
        V = build_V(4, terms)
        n, m = stationary_count(fw.lindbladian_z_dephasing(V, gl4))
        out['repl4'][label] = n
        print(f"      {label:<7s}            : {n} stationary   smallest |λ|: "
              + ' '.join(f"{x:.1e}" for x in m[:6]))
    print()

    # --- (c) the tour's ACTUAL config: N = 3, γ_deph = 0.1 + γ_T1 = 0.01 ---
    print("  (c) the tour's ACTUAL config: N=3, γ_deph=0.1 PLUS γ_T1=0.01 (replacement)")
    for label, terms in [('XX+YY', [('X', 'X'), ('Y', 'Y')])] + CASES:
        L = mlt.build_L(3, [(0, 1), (1, 2)], terms, [0.1] * 3, [0.01] * 3, J=1.0)
        n, m = stationary_count(L)
        out['repl3_t1'][label] = n
        L0 = mlt.build_L(3, [(0, 1), (1, 2)], terms, [0.1] * 3, [0.0] * 3, J=1.0)
        n2, _ = stationary_count(L0)
        out['repl3'][label] = n2
        print(f"      {label:<7s}: with T1: {n} stationary | same config T1=0: {n2} "
              f"(baseline N+1 = 4)")
    print()
    print("  Reading: in the tour's own setting the weak damping leaves one steady state for every case,")
    print("  the baseline included.")
    assert out['pert'] == {'J-defect': 6, 'XY+YX': 2, 'IY+YI': 1, 'YZ+ZY': 1, 'XZ+ZX': 1, 'XZ+XZ': 1}
    assert out['repl4']['XY+YX'] == 5
    print()
    return out


# ---------------------------------------------------------------------------
# Phase 4: reproduce the reflection's own (replacement) protocol
# ---------------------------------------------------------------------------
def phase4():
    print("=" * 96)
    print("PHASE 4  Replacement protocol reproduced (the tour: N=3, |+−+⟩, γ=0.1, T1=0.01, J=1)")
    print("=" * 96)
    N = 3
    bonds = [(0, 1), (1, 2)]
    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
    minus = np.array([1, -1], dtype=complex) / np.sqrt(2)
    psi = np.kron(plus, np.kron(minus, plus))
    rho0 = np.outer(psi, psi.conj())
    t_grid = np.linspace(0, 8.0, 200)
    gl, gt1 = [0.1] * N, [0.01] * N

    L_A = mlt.build_L(N, bonds, [('X', 'X'), ('Y', 'Y')], gl, gt1, J=1.0)
    P_A = mlt.per_site_purity_trajectory(L_A, rho0, N, t_grid)

    out = {}
    print(f"  {'case':<8s} {'S here':>9s} {'S captured':>11s} {'match':>6s} {'maxRMSE':>9s}  "
          f"reflection verdict")
    for label, terms in CASES:
        L_B = mlt.build_L(N, bonds, terms, gl, gt1, J=1.0)
        P_B = mlt.per_site_purity_trajectory(L_B, rho0, N, t_grid)
        al = np.zeros(N)
        rm = np.zeros(N)
        for i in range(N):
            a, r, _ = mlt.fit_alpha(t_grid, P_A[i], P_B[i])
            al[i], rm[i] = a, r
        S = float(np.sum(np.log(np.clip(al, 1e-30, None))))
        S_cap, rmse_cap, verdict = TOUR_CAPTURED[label]
        ok = abs(S - S_cap) < 5e-3
        out[label] = dict(S=S, rmse=float(rm.max()), match=ok)
        print(f"  {label:<8s} {S:>+9.4f} {S_cap:>+11.4f} {'OK' if ok else 'DIFF':>6s} "
              f"{rm.max():>9.1e}  {verdict}")
    print("  the same with the whole range 0.1 .. 10 searched:")
    full = {"XY+YX": -0.018, "IY+YI": -6.908, "YZ+ZY": -5.578, "XZ+ZX": 0.018, "XZ+XZ": -1.13}
    for label, terms in CASES:
        P_B = mlt.per_site_purity_trajectory(mlt.build_L(N, bonds, terms, gl, gt1, J=1.0), rho0, N, t_grid)
        tries = np.geomspace(0.1, 10, 4001)
        al = [tries[np.argmin([np.mean((CubicSpline(t_grid, P_A[i])(np.minimum(a * t_grid, 8.0)) - P_B[i]) ** 2)
                               for a in tries])] for i in range(N)]
        print(f"  {label:<8s} {np.log(al).sum():>+9.3f}   α {np.round(al, 3)}")
        assert abs(np.log(al).sum() - full[label]) < 5e-3
    print()
    return out


# ---------------------------------------------------------------------------
# Phase 4b: the same from other starts
# ---------------------------------------------------------------------------
def phase4b():
    print("=" * 96)
    print("PHASE 4b  The tour's sums from other starts")
    print("=" * 96)
    N = 3
    bonds = [(0, 1), (1, 2)]
    plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
    minus = np.array([1, -1], dtype=complex) / np.sqrt(2)
    psi_pmp = np.kron(plus, np.kron(minus, plus))
    psi_bond = fw.bonding_mode_pair_state(N, 1)
    psi_ppm = np.kron(plus, np.kron(plus, minus))
    t_grid = np.linspace(0, 8.0, 200)

    variants = [
        ('tour (|+−+⟩, T1)',   psi_pmp,  [0.1] * N, [0.01] * N),
        ('|+−+⟩, NO T1',       psi_pmp,  [0.1] * N, [0.0] * N),
        ('bonding mode, T1',   psi_bond, [0.1] * N, [0.01] * N),
        ('|++−⟩, T1',          psi_ppm,  [0.1] * N, [0.01] * N),
    ]
    out = {}
    for vlabel, psi, gl, gt1 in variants:
        rho0 = np.outer(psi, psi.conj())
        L_A = mlt.build_L(N, bonds, [('X', 'X'), ('Y', 'Y')], gl, gt1, J=1.0)
        P_A = mlt.per_site_purity_trajectory(L_A, rho0, N, t_grid)
        print(f"  variant: {vlabel}")
        print(f"    {'case':<8s} {'S':>9s} {'maxRMSE':>9s} {'eff=rms|P_B−P_A|':>17s}")
        for label, terms in CASES:
            L_B = mlt.build_L(N, bonds, terms, gl, gt1, J=1.0)
            P_B = mlt.per_site_purity_trajectory(L_B, rho0, N, t_grid)
            al = np.zeros(N)
            rm = np.zeros(N)
            for i in range(N):
                a, r, _ = mlt.fit_alpha(t_grid, P_A[i], P_B[i])
                al[i], rm[i] = a, r
            S = float(np.sum(np.log(np.clip(al, 1e-30, None))))
            eff = float(np.sqrt(np.mean((P_B - P_A) ** 2)))
            out[(vlabel, label)] = (S, float(rm.max()), eff)
            print(f"    {label:<8s} {S:>+9.4f} {rm.max():>9.1e} {eff:>17.4f}")
        print()
    return out


def main():
    t0 = time.time()
    phase1()
    phase2()
    phase4()
    phase4b()
    print(f"\n[total wall time {time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main()
