#!/usr/bin/env python3
"""Fields beside a bond on the PTF chain: what each respects, and what can stand at the end.

Uniform XY chain, light γ₀ = 0.05 on every seat; a bond changed by 0.1, or a field of strength 0.1
along X, Y or Z on one seat.

  Phase 2  at N = 3, 4, 5 the residual ‖M‖_F against the canonical Π, the pairing of the spectrum
           itself, and U(1): the bond and the X field keep Π (‖M‖ = 0), Y and Z fail it, and of
           those two only Z breaks the spectral palindrome; X and Y break U(1), Z and the bond keep it.
  Phase 3  at N = 5 the stationary modes (six with the bond, one with the X field) and the slowest
           decay rates.

What these perturbations do to the painters' curves, and where the curves end, is
simulations/ptf_final_canvas.py. Both are read in
experiments/mirror/PTF_PALINDROME_BREAKING_PERTURBATIONS.md.

The two axes are typed: bit_b → the canonical Π, the F78 single-body split (X truly, Y and Z with an
identical residual, Y soft and Z hard for a field alone), the Π² grading of F38; bit_a → U(1)
excitation conservation (X, Y flip spins; Z does not), the magnetization cousin of F61's
n_XY-parity grading.

The propagator and the fit below (RK4 with the Hamming-mask Z-dephasing) are used by
simulations/ptf_leak_scaling.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parent))
import framework as fw  # noqa: E402

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Config (canonical PTF setup)
# ---------------------------------------------------------------------------
GAMMA_0 = 0.05
J_UNIFORM = 1.0
DEFECT_BOND = (0, 1)          # the J-defect sits on this bond (ARM J)
T_MAX = 20.0
DT = 0.05
N_STEPS = int(round(T_MAX / DT))
ALPHA_BOUNDS = (0.1, 10.0)


# ---------------------------------------------------------------------------
# Operators / Hamiltonians (built from framework site ops)
# ---------------------------------------------------------------------------
def build_H_xy(N, J_list):
    """H = Σ_b (J_b/2)(X_b X_{b+1} + Y_b Y_{b+1}) on the open chain."""
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for b in range(N - 1):
        Jb = J_list[b]
        H = H + (Jb / 2.0) * (
            fw.site_op(N, b, 'X') @ fw.site_op(N, b + 1, 'X')
            + fw.site_op(N, b, 'Y') @ fw.site_op(N, b + 1, 'Y')
        )
    return H


def hamming_matrix(N):
    """popcount(a ⊕ b) matrix; Z-dephasing dissipator = -2γ₀·hamming ⊙ ρ."""
    d = 2 ** N
    idx = np.arange(d, dtype=np.uint64)
    xor = idx[:, None] ^ idx[None, :]
    h = np.zeros((d, d), dtype=np.int32)
    for i in range(N):
        h += ((xor >> np.uint64(i)) & np.uint64(1)).astype(np.int32)
    return h


def site_bloch_ops(N):
    return [(fw.site_op(N, i, 'X'), fw.site_op(N, i, 'Y'), fw.site_op(N, i, 'Z'))
            for i in range(N)]


# ---------------------------------------------------------------------------
# Lindblad RK4 (Hamming-mask Z-dephasing): the canonical N=7 PTF path
# ---------------------------------------------------------------------------
def _rhs(rho, H, hamming):
    return -1j * (H @ rho - rho @ H) - 2.0 * GAMMA_0 * hamming * rho


def _rk4_step(rho, H, hamming, dt):
    k1 = _rhs(rho, H, hamming)
    k2 = _rhs(rho + 0.5 * dt * k1, H, hamming)
    k3 = _rhs(rho + 0.5 * dt * k2, H, hamming)
    k4 = _rhs(rho + dt * k3, H, hamming)
    return rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def purity_trajectory(N, H, rho_0, bloch_ops, hamming):
    """Per-site purity P_i(t) = ½(1 + ⟨X_i⟩² + ⟨Y_i⟩² + ⟨Z_i⟩²), shape (n_t, N)."""
    rho = rho_0.copy()
    P = np.zeros((N_STEPS + 1, N))

    def record(r, row):
        for i, (Xi, Yi, Zi) in enumerate(bloch_ops):
            x = np.real(np.trace(Xi @ r))
            y = np.real(np.trace(Yi @ r))
            z = np.real(np.trace(Zi @ r))
            P[row, i] = 0.5 * (1.0 + x * x + y * y + z * z)

    record(rho, 0)
    for step in range(1, N_STEPS + 1):
        rho = _rk4_step(rho, H, hamming, DT)
        rho = 0.5 * (rho + rho.conj().T)
        record(rho, step)
    return P


# ---------------------------------------------------------------------------
# α-fit: P_A(α·t) ≈ P_B(t), best α over the whole range; for small changes, since P_A is held
# constant beyond T_MAX (simulations/ptf_final_canvas.py runs it on to t = 80)
# ---------------------------------------------------------------------------
def alpha_fit_one_site(t_grid, P_A, P_B):
    interp = interp1d(t_grid, P_A, bounds_error=False,
                      fill_value=(float(P_A[0]), float(P_A[-1])), kind='cubic')

    def mse(alpha):
        d = interp(alpha * t_grid) - P_B
        return float(np.mean(d * d))

    tries = np.geomspace(*ALPHA_BOUNDS, 201)
    k = min(max(int(np.argmin([mse(a) for a in tries])), 1), len(tries) - 2)
    res = minimize_scalar(mse, bounds=(tries[k - 1], tries[k + 1]), method='bounded',
                          options={'xatol': 1e-7})
    return float(res.x), float(np.sqrt(res.fun))


def fit_all_sites(t_grid, P_A, P_B):
    N = P_A.shape[1]
    alphas = np.zeros(N)
    rmses = np.zeros(N)
    for i in range(N):
        alphas[i], rmses[i] = alpha_fit_one_site(t_grid, P_A[:, i], P_B[:, i])
    sigma_log = float(np.sum(np.log(np.clip(alphas, 1e-30, None))))
    return alphas, rmses, sigma_log


# ---------------------------------------------------------------------------
# Phase 2: what does the field break?
#   two axes: the canonical Π (‖M‖_F)  vs  U(1) conservation ‖[H, N_exc]‖,
#   with the pairing of the spectrum itself read beside them
# ---------------------------------------------------------------------------
def _N_exc(N):
    """Excitation-number operator N_exc = Σ_i (I − Z_i)/2."""
    d = 2 ** N
    out = np.zeros((d, d), dtype=complex)
    half_I = 0.5 * np.eye(d, dtype=complex)
    for i in range(N):
        out = out + half_I - 0.5 * fw.site_op(N, i, 'Z')
    return out


def phase2():
    print("=" * 78)
    print("PHASE 2  What does the field break? the canonical Π vs U(1)")
    print("=" * 78)
    print("  Two independent axes, both at strength 0.10, and the spectrum's own pairing:")
    print("    ‖M‖_F        = ‖Π L Π⁻¹ + L + 2Σγ‖   (residual against the canonical Π; 0 ⟺ truly)")
    print("    pairErr      = largest distance from −λ − 2Σγ to the nearest eigenvalue of L")
    print("                   (the spectral palindrome holds where it sits at the eigensolver floor)")
    print("    ‖[H, N_exc]‖ = excitation (U(1)) non-conservation")
    print()

    h = 0.10
    for N in (3, 4, 5):
        Sigma_gamma = N * GAMMA_0
        gamma_l = [GAMMA_0] * N
        H_A = build_H_xy(N, [J_UNIFORM] * (N - 1))
        Nexc = _N_exc(N)

        def res_norm(H):
            L = fw.lindbladian_z_dephasing(H, gamma_l)
            return float(np.linalg.norm(fw.palindrome_residual(L, Sigma_gamma, N)))

        def u1(H):
            return float(np.linalg.norm(H @ Nexc - Nexc @ H))

        def pair_err(H):
            ev = np.linalg.eigvals(fw.lindbladian_z_dephasing(H, gamma_l))
            target = -ev - 2 * Sigma_gamma
            return float(np.abs(ev[None, :] - target[:, None]).min(axis=1).max())

        J_list = [J_UNIFORM] * (N - 1)
        J_list[0] = J_UNIFORM + h
        H_J = build_H_xy(N, J_list)
        H_X = H_A + h * fw.site_op(N, 0, 'X')
        H_Y = H_A + h * fw.site_op(N, 0, 'Y')
        H_Z = H_A + h * fw.site_op(N, 0, 'Z')
        H_gX = H_A + h * sum(fw.site_op(N, i, 'X') for i in range(N))

        rows = [
            ("uniform XY",        H_A),
            ("+ J-defect bond01", H_J),
            ("+ X-field site0",   H_X),
            ("+ Y-field site0",   H_Y),
            ("+ Z-field site0",   H_Z),
            ("+ global ΣX field", H_gX),
        ]
        print(f"  --- N={N} ---")
        print(f"  {'perturbation':<20s}{'‖M‖_F':>12s}{'canonical Π':>12s}"
              f"{'pairErr':>11s}{'‖[H,Nexc]‖':>13s}{'U(1)':>8s}")
        for tag, H in rows:
            m = res_norm(H)
            p = pair_err(H)
            u = u1(H)
            pal = "truly" if m < 1e-9 else "not truly"
            u1tag = "conserv" if u < 1e-9 else "BROKEN"
            print(f"  {tag:<20s}{m:>12.2e}{pal:>12s}{p:>11.2e}{u:>13.2e}{u1tag:>8s}")
        print()

    # Structural assertions (N=4 anchor)
    N = 4
    gamma_l = [GAMMA_0] * N
    Sigma_gamma = N * GAMMA_0
    H_A = build_H_xy(N, [J_UNIFORM] * (N - 1))
    Nexc = _N_exc(N)
    H_X = H_A + h * fw.site_op(N, 0, 'X')
    L_X = fw.lindbladian_z_dephasing(H_X, gamma_l)
    m_X = float(np.linalg.norm(fw.palindrome_residual(L_X, Sigma_gamma, N)))
    u_X = float(np.linalg.norm(H_X @ Nexc - Nexc @ H_X))
    u_A = float(np.linalg.norm(H_A @ Nexc - Nexc @ H_A))
    assert m_X < 1e-9, f"surprise refuted? X-field broke palindrome: {m_X}"
    assert u_A < 1e-9, f"uniform XY does not conserve U(1)?? {u_A}"
    assert u_X > 1e-6, f"X-field did not break U(1): {u_X}"

    # Why the Y field keeps the spectrum: diag(1, −i) on every site commutes with
    # every Z_l (so with the dephasing), leaves XX + YY unchanged and turns Y into X.
    # Its entries are 1 and −i, so the conjugation is exact in floating point.
    U = np.array([[1.0]], dtype=complex)
    for _ in range(N):
        U = np.kron(U, np.diag([1.0, -1j]))
    H_Y = H_A + h * fw.site_op(N, 0, 'Y')
    gauge_residual = float(np.abs(U @ H_Y @ U.conj().T - H_X).max())
    print(f"  diag(1, −i) on every site carries the Y-field H onto the X-field H: "
          f"max residual {gauge_residual!r}")
    assert gauge_residual == 0.0, f"the Y→X gauge is not exact: {gauge_residual}"

    print("  READING: the J-defect respects both axes. The X field keeps the spectral palindrome")
    print("  (‖M‖ ≈ 0) and breaks U(1); the Z field keeps U(1) and breaks the palindrome (pairErr ≠ 0);")
    print("  the Y field has the same ‖M‖ as the Z field, yet its spectrum pairs.")
    print()


# ---------------------------------------------------------------------------
# Phase 3: stationary modes and slowest Liouvillian decay rates under each perturbation
# ---------------------------------------------------------------------------
def phase3():
    print("=" * 78)
    print("PHASE 3  Stationary modes and slowest decay rates Re(λ) at N=5, ε=0.10")
    print("=" * 78)
    N = 5
    eps = 0.10
    n_show = 12

    chain = fw.ChainSystem(N, gamma_0=GAMMA_0, J=J_UNIFORM, topology='chain', H_type='xy')
    L_A = chain.L

    # J-defect Liouvillian: add ε·V_L on bond (0,1)
    V_J = fw.bond_perturbation(N, DEFECT_BOND, kind='XY')
    L_BJ = L_A + eps * V_J

    # transverse-field Liouvillian: add ε·(−i[X_0,·]) (same vec convention)
    X0 = fw.site_op(N, 0, 'X')
    Id = np.eye(2 ** N, dtype=complex)
    V_h = -1j * (np.kron(X0, Id) - np.kron(Id, X0.T))
    L_Bh = L_A + eps * V_h

    def rates_and_stationary(L, k, tol=1e-9):
        ev = np.linalg.eigvals(L)
        rate = -np.real(ev)                       # decay rate = -Re(λ) ≥ 0
        n_stat = int(np.sum(rate < tol))
        return np.sort(rate)[:k], n_stat

    rA, stat_A = rates_and_stationary(L_A, n_show)
    rJ, stat_J = rates_and_stationary(L_BJ, n_show)
    rh, stat_h = rates_and_stationary(L_Bh, n_show)

    print(f"  stationary modes (|Re λ| < 1e-9, the F4 sector projectors):")
    print(f"    baseline                : {stat_A}")
    print(f"    + J-defect (Π & U(1) ok): {stat_J}")
    print(f"    + field    (U(1) broken): {stat_h}")
    print()

    print(f"  slowest {n_show} decay rates -Re(λ), sorted ascending:")
    print(f"  {'#':>3s} {'baseline':>12s} {'+J-defect':>12s} {'Δ_J':>10s} "
          f"{'+field':>12s} {'Δ_h':>10s}")
    for i in range(n_show):
        print(f"  {i:>3d} {rA[i]:>12.6f} {rJ[i]:>12.6f} {rJ[i]-rA[i]:>+10.2e} "
              f"{rh[i]:>12.6f} {rh[i]-rA[i]:>+10.2e}")
    print()
    print(f"  max |Δ decay rate| over slowest {n_show} modes:")
    print(f"    J-defect (Π-respecting): {np.max(np.abs(rJ - rA)):.2e}")
    print(f"    field (U(1)-breaking)  : {np.max(np.abs(rh - rA)):.2e}")
    print()
    print("  Reading: the stationary modes are the independent states the chain can come to rest in. The bond")
    print("  keeps all six, one for each excitation number; the field leaves one, and every site's purity ends at ½.")
    assert (stat_A, stat_J, stat_h) == (N + 1, N + 1, 1)
    print()


def main():
    phase2()
    phase3()


if __name__ == "__main__":
    main()
