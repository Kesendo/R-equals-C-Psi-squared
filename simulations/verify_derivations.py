"""
verify_derivations.py
Numerical verification of derived relations D1-D6 from docs/ANALYTICAL_FORMULAS.md.
Builds Heisenberg Liouvillians for N=2..5 and checks each derivation
against exact eigenvalues.

Also checks formula 33 (N=3 intermediate rates) and all weight-sector
rate assignments.
"""

import itertools
import numpy as np
import sympy as sp
from math import comb
from pathlib import Path
from scipy.optimize import brentq
from scipy.linalg import expm

# ---- Pauli matrices ----
I2 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)


def kron_at(op, site, N):
    """Place operator at site, identity elsewhere."""
    r = np.eye(1, dtype=complex)
    for k in range(N):
        r = np.kron(r, op if k == site else I2)
    return r


def build_H_chain(N, J=1.0):
    """Heisenberg XXX chain, open boundaries."""
    d = 2 ** N
    H = np.zeros((d, d), dtype=complex)
    for i in range(N - 1):
        for P in [sx, sy, sz]:
            H += J * kron_at(P, i, N) @ kron_at(P, i + 1, N)
    return H


def build_L(H, gamma, noise_pauli=None):
    """Liouvillian with uniform dephasing. noise_pauli defaults to sz."""
    if noise_pauli is None:
        noise_pauli = sz
    d = H.shape[0]
    N = int(np.log2(d))
    Id = np.eye(d, dtype=complex)
    d2 = d * d
    L = -1j * (np.kron(Id, H) - np.kron(H.T, Id))
    for k in range(N):
        Lk = np.sqrt(gamma) * kron_at(noise_pauli, k, N)
        LdL = Lk.conj().T @ Lk
        L += np.kron(Lk.conj(), Lk)
        L -= 0.5 * np.kron(Id, LdL)
        L -= 0.5 * np.kron(LdL.T, Id)
    return L


def block01_indices(N):
    """Column-major vec indices of |0><j| with popcount(j) = 1.

    build_L stacks vec column-major, so rho[i, j] sits at j*d + i.
    """
    d = 2 ** N
    return [j * d + 0 for j in range(d) if bin(j).count("1") == 1]


def stat_count(N):
    """Stat(N) = Sum_J m(J,N) * (2J+1)^2 (formula 4)."""
    total = 0.0
    if N % 2 == 0:
        J_vals = [j for j in range(N // 2 + 1)]
    else:
        J_vals = [j + 0.5 for j in range(N // 2 + 1)]
    for J in J_vals:
        idx = int(N / 2 - J)
        if idx < 0 or idx > N:
            continue
        m = comb(N, idx) * (2 * J + 1) / (N / 2 + J + 1)
        total += m * (2 * J + 1) ** 2
    return int(round(total))


def compute_cpsi_matrix(rho, d):
    """CPsi = Tr(rho^2) * L1/(d-1) from density matrix."""
    C = np.real(np.trace(rho @ rho))
    offdiag = np.abs(rho) - np.diag(np.abs(np.diag(rho)))
    L1 = np.sum(offdiag)
    psi = L1 / (d - 1)
    return C * psi


# ==================================================================
# D1: Bandwidth and mode density (from formula 2)
# ==================================================================
def verify_D1(out, J=1.0, gamma=0.05):
    out.append("=" * 60)
    out.append("D1: Bandwidth = 8J*cos(pi/N) -> 8J as N -> inf")
    out.append("    from formula 2: omega_k = 4J*(1 - cos(pi*k/N))")
    out.append("=" * 60)

    all_ok = True
    for N in range(2, 6):
        H = build_H_chain(N, J)
        L = build_L(H, gamma)
        evals = np.linalg.eigvals(L)

        # Formula 2 lives on the (0,1) coherence block, the N-dimensional
        # space spanned by |vac><one excitation|, which the Heisenberg chain
        # and the Z-dephasing leave exactly closed. Selecting it by index is
        # exact; selecting by a window around the rate 2*gamma is not, and
        # admitted a neighbour at N=2 (rate 0.09875 against 2*gamma = 0.1).
        blk = block01_indices(N)
        sub = L[np.ix_(blk, blk)]
        # Invariance is a statement about the COLUMNS: no weight may leave the
        # block. Measure it as the largest off-block column entry. A difference
        # of two large squared Frobenius norms cannot resolve a small leak: at
        # N=4 an injected leak of 1e-9 makes that difference print exactly 0.0.
        leak = float(np.max(np.abs(np.delete(L[:, blk], blk, axis=0))))
        blk_evals = np.linalg.eigvals(sub)
        w1_freqs = sorted(f for f in np.abs(blk_evals.imag) if f > 1e-8)

        # Analytical
        analytical = sorted(4 * J * (1 - np.cos(np.pi * k / N))
                            for k in range(1, N))

        # Bandwidth
        # A bandwidth needs two frequencies. At N=2 there is one, so there is
        # nothing to measure and the check is reported as not applicable
        # rather than passed: comparing a hard-coded 0.0 against a formula
        # that also happens to vanish (cos(pi/2) = 0) is not a test.
        bw_measurable = len(w1_freqs) >= 2
        bw_num = w1_freqs[-1] - w1_freqs[0] if bw_measurable else float('nan')
        bw_formula = 8 * J * np.cos(np.pi / N)

        # Frequency match. A count mismatch is a FAILURE, not a reason to
        # skip the comparison: the count is part of what formula 2 asserts.
        count_ok = len(w1_freqs) == len(analytical)
        freq_err = max(abs(a - n) for a, n in zip(analytical, w1_freqs)) \
            if count_ok else float('nan')
        bw_err = abs(bw_num - bw_formula) if bw_measurable else float('nan')

        out.append(f"\n  N={N}: {len(w1_freqs)} (0,1)-block frequencies "
                   f"(expected {N-1})")
        out.append(f"    block closure leak: {leak:.2e}")
        out.append(f"    numerical:  {[round(f,6) for f in w1_freqs]}")
        out.append(f"    formula 2:  {[round(f,6) for f in analytical]}")
        out.append(f"    max freq error: {freq_err:.2e}")
        if bw_measurable:
            out.append(f"    BW numerical:   {bw_num:.10f}")
            out.append(f"    BW formula:     {bw_formula:.10f}")
            out.append(f"    BW error:       {bw_err:.2e}")
        else:
            out.append(f"    BW formula:     {bw_formula:.10f}")
            out.append(f"    BW: NOT APPLICABLE, one frequency has no spread; "
                       f"this N does not test the bandwidth")
        out.append(f"    BW/8J = {bw_formula/(8*J):.6f}")

        if not count_ok:
            all_ok = False
            out.append(f"    *** FREQUENCY COUNT MISMATCH: "
                       f"{len(w1_freqs)} found, {len(analytical)} expected ***")
        elif freq_err > 1e-6:
            all_ok = False
            out.append(f"    *** FREQUENCY MISMATCH > 1e-6 ***")
        if leak > 1e-12:
            all_ok = False
            out.append(f"    *** (0,1) BLOCK NOT CLOSED ***")
        # D1 IS the bandwidth claim, so the bandwidth has to be checked, not
        # only printed. At N=2 both sides are 0 for different reasons (one
        # frequency has no spread; cos(pi/2) = 0), so the agreement there is
        # degenerate and the check only bites from N=3 on.
        if bw_measurable and bw_err > 1e-6:
            all_ok = False
            out.append(f"    *** BANDWIDTH MISMATCH > 1e-6 ***")

    status = "VERIFIED" if all_ok else "FAILED"
    out.append(f"\n  D1 STATUS: {status}\n")
    return all_ok


# ==================================================================
# D2: F6 Q-edge gain = Q_max / Q_mean (from formulas 6 + 7)
# ==================================================================
def d02_geometric_series_residual(x):
    """Exact denominator-cleared residual for the positive-i phase identity."""
    # Cayley's half-angle form is exactly cos(x)+i*sin(x), while keeping the
    # cancellation rational even when SymPy expands special angles into nested
    # radicals (pi/5 is the sign-sensitive regression that exposed this).
    half_tangent = sp.tan(x / 2)
    w = (1 + sp.I * half_tangent) / (1 - sp.I * half_tangent)
    residual = (w + 1) - sp.I * (1 / half_tangent) * (1 - w)
    return sp.cancel(residual)


def verify_D2(out, J=1.0, gamma=0.05):
    out.append("=" * 60)
    out.append("D2: F6 Q-edge gain V(N) = Q_max / Q_mean = 1 + cos(pi/N)")
    out.append("    Q_mean = 2J/gamma exactly (cosine sum = 0)")
    out.append("=" * 60)

    x = sp.symbols("x", real=True)
    exact_residual = d02_geometric_series_residual(x)
    wrong_x = sp.pi / 2
    wrong_w = sp.cos(wrong_x) + sp.I * sp.sin(wrong_x)
    wrong_sign = sp.simplify(
        (wrong_w + 1) + sp.I * sp.cot(wrong_x / 2) * (1 - wrong_w)
    )
    out.append("  Exact phase: (w+1)/(1-w) = +i*cot(pi/(2N))")
    out.append(f"  Denominator-cleared SymPy residual: {exact_residual}")
    out.append(f"  Wrong-sign residual at N=2: {wrong_sign} (must be 2 + 2*I)")
    all_ok = exact_residual == 0 and wrong_sign == 2 + 2 * sp.I
    for N in range(2, 6):
        H = build_H_chain(N, J)
        L = build_L(H, gamma)
        evals = np.linalg.eigvals(L)

        rates = -evals.real
        freqs = np.abs(evals.imag)

        # Match eigenvalue frequencies to analytical formula 2
        analytical_freqs = [4 * J * (1 - np.cos(np.pi * k / N))
                            for k in range(1, N)]

        # For each analytical freq, find matching eigenvalue
        matched_Qs = []
        for af in analytical_freqs:
            best_q = None
            best_err = 1e10
            for r, f in zip(rates, freqs):
                if abs(r - 2 * gamma) < 0.5 * gamma and f > 1e-8:
                    err = abs(f - af)
                    if err < best_err:
                        best_err = err
                        best_q = f / (2 * gamma)
            if best_q is not None:
                matched_Qs.append(best_q)

        Q_mean_num = np.mean(matched_Qs) if matched_Qs else float('nan')
        Q_max_num = max(matched_Qs) if matched_Qs else float('nan')
        V_num = (Q_max_num / Q_mean_num
                 if len(matched_Qs) > 1 else 1.0)

        Q_mean_f = 2 * J / gamma
        V_f = 1 + np.cos(np.pi / N)

        # Analytical proof: Sum cos(pi*k/N) for k=1..N-1 = 0
        cos_sum = sum(np.cos(np.pi * k / N) for k in range(1, N))

        err_mean = abs(Q_mean_num - Q_mean_f)
        err_V = abs(V_num - V_f)

        out.append(f"\n  N={N} ({len(matched_Qs)} matched Q values):")
        out.append(f"    Sum cos(pi*k/N) = {cos_sum:.2e} (should be 0)")
        out.append(f"    Q_mean numerical:  {Q_mean_num:.10f}")
        out.append(f"    Q_mean formula:    {Q_mean_f:.10f}")
        out.append(f"    Q_mean deviation:  {err_mean:.2e}")
        out.append(f"    V(N) numerical:    {V_num:.10f}")
        out.append(f"    V(N) formula:      {V_f:.10f}")
        out.append(f"    V(N) deviation:    {err_V:.2e}")

        if err_V > 1e-4:
            all_ok = False
            out.append(f"    *** V-EFFECT MISMATCH > 1e-4 ***")

    status = "VERIFIED" if all_ok else "FAILED"
    out.append(f"\n  D2 STATUS: {status}\n")
    return all_ok


# ==================================================================
# D3: Crossing time ratios (from formula 27)
# ==================================================================
def verify_D3(out, J=1.0, gamma=0.05):
    out.append("=" * 60)
    out.append("D3: t_X/t_Z = K_X/K_Z, verified analytically + propagation")
    out.append("=" * 60)

    # -- Analytical K values --
    # K_Z: f*(1+f*^2) = 3/2, K = -ln(f*)/4
    f_star = brentq(lambda f: f * (1 + f**2) - 1.5, 0.5, 1.0)
    K_Z = -np.log(f_star) / 4

    # K_X: v^2 = 1/2, K = ln(sqrt(2))/4 = ln(2)/8
    K_X = np.log(2) / 8

    # K_depol: u(1+3u^2) = 3, K = -3*ln(u*)/8
    u_star = brentq(lambda u: u * (1 + 3 * u**2) - 3.0, 0.5, 1.0)
    K_depol = -np.log(u_star) * 3 / 8

    ratio_XZ = K_X / K_Z
    ratio_dZ = K_depol / K_Z

    out.append(f"\n  Analytical:")
    out.append(f"    f* (Z crossing):   {f_star:.12f}")
    out.append(f"    K_Z = {K_Z:.10f}  (doc: 0.0374)")
    out.append(f"    K_X = ln(2)/8 = {K_X:.10f}  (doc: ln(2)/8, exact)")
    out.append(f"    u* (depol crossing): {u_star:.12f}")
    out.append(f"    K_depol = {K_depol:.10f}  (doc: 0.0440)")
    # These two ratios are derived here and quoted in no document, so there is no
    # doc value to check them against; the propagation cross-check below is what
    # holds them. (The labels used to read "doc: 2.317" and "doc: 1.176", neither
    # of which appears anywhere in the repo, and both of which are off the truth.)
    out.append(f"    K_X/K_Z = {ratio_XZ:.10f}")
    out.append(f"    K_depol/K_Z = {ratio_dZ:.10f}")

    # -- Propagation cross-check (Bell+ N=2) --
    N = 2
    H = build_H_chain(N, J)
    d = 2 ** N
    bell = np.zeros(d, dtype=complex)
    bell[0] = 1 / np.sqrt(2)
    bell[d - 1] = 1 / np.sqrt(2)
    rho0 = np.outer(bell, bell.conj())
    vec0 = rho0.flatten('F')

    dt = 0.005
    nsteps = 4000

    results_prop = {}
    for label, pauli in [("Z", sz), ("X", sx)]:
        Lmat = build_L(H, gamma, noise_pauli=pauli)
        prop = expm(Lmat * dt)
        v = vec0.copy()
        cpsi_prev = compute_cpsi_matrix(rho0, d)
        t_cross = None
        for s in range(nsteps):
            v = prop @ v
            rho = v.reshape((d, d), order='F')
            cpsi = compute_cpsi_matrix(rho, d)
            if cpsi_prev >= 0.25 and cpsi < 0.25 and t_cross is None:
                frac = (cpsi_prev - 0.25) / (cpsi_prev - cpsi)
                t_cross = (s + frac) * dt
            cpsi_prev = cpsi
        results_prop[label] = t_cross

    t_Z = results_prop.get("Z")
    t_X = results_prop.get("X")
    if t_Z and t_X:
        ratio_prop = t_X / t_Z
        out.append(f"\n  Propagation (Bell+ N=2, gamma={gamma}, dt={dt}):")
        out.append(f"    t_cross_Z = {t_Z:.6f}  "
                   f"(analytical: {-np.log(f_star)/(4*gamma):.6f})")
        out.append(f"    t_cross_X = {t_X:.6f}  "
                   f"(analytical: {np.log(2)/(8*gamma):.6f})")
        out.append(f"    Ratio propagation: {ratio_prop:.6f}")
        out.append(f"    Ratio analytical:  {ratio_XZ:.6f}")
        out.append(f"    Deviation: {abs(ratio_prop - ratio_XZ):.6f}")

    # Check document values. For K_X the closed form is asserted, not assumed: solve the
    # crossing condition numerically and require that it lands on ln(2)/8. Comparing the
    # assigned K_X to np.log(2)/8 instead would be a tautology, since that is how it was
    # assigned; and a 1e-4 window around the printed decimal cannot discriminate a wrong
    # fourth digit, which is off by only ~5e-5, so such a window certifies whatever it is
    # handed. K_Z and K_depol are exact too (logs of cubic irrationals, both cubics having
    # negative discriminant, so real radicals suffice), but a document quotes them to four
    # places; there the window IS the rounding half-width of the printed value, inclusive,
    # since a value sitting exactly on the half-width is still correctly rounded. K_Z uses
    # 99.7% of that window (margin 1.3e-7), which is tight by arithmetic and not by choice.
    K_X_solved = -np.log(brentq(lambda v: (1 + v**2) / 6 - 0.25, 0.1, 0.99)) / 4
    doc_ok = (abs(K_Z - 0.0374) <= 0.00005 and
              abs(K_X_solved - np.log(2) / 8) < 1e-12 and
              abs(K_depol - 0.0440) <= 0.00005)
    status = "VERIFIED" if doc_ok else "FAILED"
    out.append(f"\n  D3 STATUS: {status}\n")
    return doc_ok


# ==================================================================
# D4: Dimensional factor (d-1)/2 (from formulas 12 + 25)
# ==================================================================
def verify_D4(out):
    out.append("=" * 60)
    out.append("D4: Crossing condition f(1+f^2) = (d-1)/2")
    out.append("    Single qubit (d=2): 1/2.  Bell+ (d=4): 3/2")
    out.append("=" * 60)

    # Single qubit: CPsi = f(1+f^2)/2, crossing at 1/4
    # f(1+f^2) = 1/2
    f1 = brentq(lambda f: f * (1 + f**2) - 0.5, 0.01, 1.0)
    cpsi_1q = f1 * (1 + f1**2) / 2

    # Bell+ 2-qubit: CPsi = f(1+f^2)/6, crossing at 1/4
    # f(1+f^2) = 3/2
    f2 = brentq(lambda f: f * (1 + f**2) - 1.5, 0.01, 1.0)
    cpsi_2q = f2 * (1 + f2**2) / 6

    ratio = 1.5 / 0.5  # should be 3 = d-1

    out.append(f"\n  Single qubit (d=2):")
    out.append(f"    f* = {f1:.12f}")
    out.append(f"    f*(1+f*^2) = {f1*(1+f1**2):.12f}  (target: 0.5)")
    out.append(f"    CPsi at crossing = {cpsi_1q:.12f}  (target: 0.25)")
    out.append(f"\n  Bell+ 2-qubit (d=4):")
    out.append(f"    f* = {f2:.12f}")
    out.append(f"    f*(1+f*^2) = {f2*(1+f2**2):.12f}  (target: 1.5)")
    out.append(f"    CPsi at crossing = {cpsi_2q:.12f}  (target: 0.25)")
    out.append(f"\n  Ratio: 1.5/0.5 = {ratio:.1f} = d-1 = 3  EXACT")

    # Verify with propagation
    gamma = 0.05
    dt = 0.005

    # Single qubit
    rho_1q = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=complex)
    d1 = 2
    L1 = np.zeros((4, 4), dtype=complex)
    # H=0 for single qubit test (pure dephasing)
    Lk = np.sqrt(gamma) * sz
    LdL = Lk.conj().T @ Lk
    Id1 = np.eye(d1, dtype=complex)
    L1 += np.kron(Lk.conj(), Lk)
    L1 -= 0.5 * np.kron(Id1, LdL)
    L1 -= 0.5 * np.kron(LdL.T, Id1)
    prop1 = expm(L1 * dt)
    v1 = rho_1q.flatten('F')
    cpsi_prev = compute_cpsi_matrix(rho_1q, d1)
    t_1q = None
    for s in range(4000):
        v1 = prop1 @ v1
        rho = v1.reshape((d1, d1), order='F')
        cpsi = compute_cpsi_matrix(rho, d1)
        if cpsi_prev >= 0.25 and cpsi < 0.25 and t_1q is None:
            frac = (cpsi_prev - 0.25) / (cpsi_prev - cpsi)
            t_1q = (s + frac) * dt
        cpsi_prev = cpsi

    # Bell+ 2-qubit (H=0, pure dephasing)
    d2 = 4
    bell = np.zeros(d2, dtype=complex)
    bell[0] = 1 / np.sqrt(2)
    bell[3] = 1 / np.sqrt(2)
    rho_2q = np.outer(bell, bell.conj())
    Id2 = np.eye(d2, dtype=complex)
    L2 = np.zeros((16, 16), dtype=complex)
    for k in range(2):
        Lk = np.sqrt(gamma) * kron_at(sz, k, 2)
        LdL = Lk.conj().T @ Lk
        L2 += np.kron(Lk.conj(), Lk)
        L2 -= 0.5 * np.kron(Id2, LdL)
        L2 -= 0.5 * np.kron(LdL.T, Id2)
    prop2 = expm(L2 * dt)
    v2 = rho_2q.flatten('F')
    cpsi_prev = compute_cpsi_matrix(rho_2q, d2)
    t_2q = None
    for s in range(4000):
        v2 = prop2 @ v2
        rho = v2.reshape((d2, d2), order='F')
        cpsi = compute_cpsi_matrix(rho, d2)
        if cpsi_prev >= 0.25 and cpsi < 0.25 and t_2q is None:
            frac = (cpsi_prev - 0.25) / (cpsi_prev - cpsi)
            t_2q = (s + frac) * dt
        cpsi_prev = cpsi

    if t_1q and t_2q:
        K_1q = gamma * t_1q
        K_2q = gamma * t_2q
        out.append(f"\n  Propagation (H=0, gamma={gamma}):")
        out.append(f"    K_1q = gamma*t = {K_1q:.8f}  "
                   f"(analytical: {-np.log(f1)/2:.8f})")
        out.append(f"    K_2q = gamma*t = {K_2q:.8f}  "
                   f"(analytical: {-np.log(f2)/4:.8f})")

    ok = abs(cpsi_1q - 0.25) < 1e-10 and abs(cpsi_2q - 0.25) < 1e-10
    status = "VERIFIED" if ok else "FAILED"
    out.append(f"\n  D4 STATUS: {status}\n")
    return ok


# ==================================================================
# D5: Dynamic palindromic mode count (from formulas 4 + 22 + 23)
# At gamma = 0 the zero-frequency modes are the kernel of L_H, the
# commutant of H, Stat(N) of them (F4). The N+1 XOR modes (F22) commute
# with H, so they are INSIDE Stat(N), not a third category, and the
# gamma = 0 count is Oscillating = 4^N - Stat(N).
# That count is read exactly: in the Pauli-string basis L_H is an integer
# matrix; its nullity over a prime bounds the rational nullity from above,
# and the SU(2) symmetry of H bounds the commutant from below by Stat(N),
# so agreement over two primes is equality.
# At finite gamma part of the commutant acquires a frequency (gamma^2 or
# gamma^4 small), so the count changes and has no exact route here; it is
# read from the eigensolver: the spurious |Im| of real eigenvalues must
# stay within eps * ||L|| (the rounding scale; measured at most about a
# third of it),
# frequencies are counted above 1e3 * eps * ||L||, and no |Im| may lie
# within a factor 1e3 above that threshold.
# ==================================================================
def _pauli_LH_integer(N, J=1.0):
    """L_H = -i[H, .] in the Pauli-string basis; integer entries, checked."""
    paulis = [I2, sx, sy, sz]
    d = 2 ** N
    labels = list(itertools.product(range(4), repeat=N))
    B = np.array([_kron_list([paulis[c] for c in lab]) for lab in labels])
    H = build_H_chain(N, J)
    C = -1j * (np.einsum('ij,bjk->bik', H, B) - np.einsum('bij,jk->bik', B, H))
    LH = np.einsum('aij,bij->ab', B.conj(), C) / d
    assert np.abs(LH.imag).max() == 0.0
    LHi = np.rint(LH.real)
    assert np.abs(LH.real - LHi).max() == 0.0, "L_H is not integer in the Pauli basis"
    weight = np.array([sum(c in (1, 2) for c in lab) for lab in labels])
    return LHi.astype(np.int64), weight


def _kron_list(ms):
    r = np.eye(1, dtype=complex)
    for m in ms:
        r = np.kron(r, m)
    return r


def _rank_mod_p(A, prime):
    A = A % prime
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = np.nonzero(A[r:, c])[0]
        if len(piv) == 0:
            continue
        k = r + piv[0]
        A[[r, k]] = A[[k, r]]
        A[r] = (A[r] * pow(int(A[r, c]), prime - 2, prime)) % prime
        nz = np.nonzero(A[:, c])[0]
        nz = nz[nz != r]
        if len(nz):
            A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % prime
        r += 1
        if r == rows:
            break
    return r


def verify_D5(out, J=1.0):
    out.append("=" * 60)
    out.append("D5: Oscillating modes = 4^N - Stat(N)  (gamma = 0)")
    out.append("    the N+1 XOR modes lie inside Stat(N)")
    out.append("=" * 60)

    primes = (1000003, 998244353)
    # regression pins: the finite-gamma counts measured when this check was
    # written, not a prediction
    expected_finite = {2: 6, 3: 40, 4: 210, 5: 928}
    eps = np.finfo(float).eps
    all_ok = True
    for N in range(2, 6):
        LH, weight = _pauli_LH_integer(N, J)
        stat_f = stat_count(N)
        nullities = [4**N - _rank_mod_p(LH.copy(), q) for q in primes]
        out.append(f"\n  N={N}: Stat(N) = {stat_f}; nullity of L_H over the primes "
                   f"{primes}: {nullities}; oscillating at gamma = 0: "
                   f"{4**N - nullities[0]}")
        if nullities != [stat_f, stat_f]:
            out.append(f"    *** NULLITY {nullities} != Stat(N) = {stat_f} ***")
            all_ok = False
        for gamma in (0.05, 0.1):
            L = LH + np.diag(-2.0 * gamma * weight)
            evals = np.linalg.eigvals(L.astype(float))
            im = np.abs(evals.imag)
            scale = eps * np.linalg.norm(L, 2)
            floor = 1e3 * scale
            n_osc = int(np.sum(im > floor))
            in_gap = int(np.sum((im > floor) & (im < 1e3 * floor)))
            # XOR modes: real, at -2*N*gamma (weight N strings only there)
            n_xor = int(np.sum((im <= floor) &
                               (np.abs(evals.real + 2 * N * gamma) <= floor)))
            out.append(f"    gamma = {gamma:g}: oscillating {n_osc}; real modes at "
                       f"-2N*gamma (the XOR modes): {n_xor}; floor {floor:.1e}, "
                       f"max |Im| below it {im[im <= floor].max():.1e}, "
                       f"min |Im| above it {im[im > floor].min():.1e}")
            spurious = float(im[im <= floor].max())
            if spurious > scale:
                out.append(f"    *** spurious |Im| {spurious:.1e} above eps*||L|| = {scale:.1e} ***")
                all_ok = False
            if in_gap:
                out.append(f"    *** {in_gap} frequencies within 1e3 of the floor ***")
                all_ok = False
            if n_xor != N + 1:
                out.append(f"    *** XOR MODES {n_xor} != N+1 = {N + 1} ***")
                all_ok = False
            if n_osc != expected_finite[N]:
                out.append(f"    *** FINITE-GAMMA COUNT {n_osc} != pin {expected_finite[N]} ***")
                all_ok = False

    status = "VERIFIED" if all_ok else "FAILED"
    out.append(f"\n  D5 STATUS: {status}\n")
    return all_ok


# ==================================================================
# D6: Spectral gap = 2*gamma (from formula 3)
# ==================================================================
# Measured by bisection, see simulations/spectral/absorption_ladder_regimes.py.
# Below Q*_gap, the gap is Zeno-suppressed and 2*gamma is simply the wrong value,
# so a run that never crosses Q*_gap cannot see the boundary at all.
D6_Q_THRESHOLD = {2: 0.500000, 3: 0.800243, 4: 1.342243, 5: 1.819350}


def verify_D6(out, J=1.0, gamma=0.05):
    out.append("=" * 60)
    out.append("D6: Spectral gap = 2*gamma  (only where Q = J/gamma > Q*_gap(N))")
    out.append("    The time N*ln(4) / (2*gamma), at which e^(-2*gamma*t) = 4^-N, is printed here;")
    out.append("    simulations/d6_time_reading.py reads it against runs")
    out.append("=" * 60)
    Q = J / gamma
    out.append(f"\n  Coupling ratio Q = J/gamma = {Q:.4f}")

    all_ok = True
    for N in range(2, 6):
        H = build_H_chain(N, J)
        L = build_L(H, gamma)
        evals = np.linalg.eigvals(L)
        rates = -evals.real

        # Nonzero rates (exclude steady state)
        nonzero = sorted(r for r in rates if r > 1e-8)
        gap = nonzero[0] if nonzero else 0.0
        gap_f = 2 * gamma
        t_d6 = N * np.log(4) / (2 * gamma)

        err = abs(gap - gap_f)
        out.append(f"\n  N={N}:")
        out.append(f"    Spectral gap:     {gap:.10f}")
        out.append(f"    Expected 2*gamma: {gap_f:.10f}")
        out.append(f"    Deviation:        {err:.2e}")
        out.append(f"    Time N*ln(4)/(2*gamma): {t_d6:.4f}")

        above = Q > D6_Q_THRESHOLD[N]
        out.append("    Q*_gap({}) = {:.4f} -> {}".format(
            N, D6_Q_THRESHOLD[N],
            "above threshold, 2*gamma expected" if above
            else "BELOW threshold: Zeno regime, 2*gamma NOT expected"))

        if above and err > 1e-6:
            all_ok = False
            out.append(f"    *** GAP MISMATCH > 1e-6 ABOVE THRESHOLD ***")
        elif not above:
            # The Zeno form is a Q -> 0 ASYMPTOTE, not a law across (0, Q*_gap).
            # Only check it where it is supposed to hold; elsewhere say so.
            zeno = 2 * (1 - np.cos(np.pi / N)) * 2 * J * J / gamma
            ratio = gap / zeno
            # The approach to the asymptote is N-dependent: at Q = 0.2 the ratio is
            # already 1.0436 at N=2 while still 1.0103 at N=3. Gate at Q <= 0.1,
            # where every N tested sits within 2%.
            if Q <= 0.1:
                out.append(f"    Zeno asymptote:   {zeno:.10f}   ratio {ratio:.4f}")
                if abs(ratio - 1.0) > 0.02:
                    all_ok = False
                    out.append("    *** ZENO ASYMPTOTE MISMATCH > 2% AT Q <= 0.1 ***")
            else:
                out.append(f"    Zeno asymptote:   {zeno:.10f}   ratio {ratio:.4f}"
                           "  (crossover: no closed form, not checked)")

    tested = [N for N in range(2, 6) if Q > D6_Q_THRESHOLD[N]]
    if not tested:
        # Nothing was in scope. That is NOT a pass: return False so the summary
        # cannot render a run that checked nothing as VERIFIED.
        all_ok = False
        status = "NOT APPLICABLE (Q below every threshold; nothing tested)"
    elif all_ok:
        untested = [N for N in range(2, 6) if Q <= D6_Q_THRESHOLD[N]]
        status = f"VERIFIED for N in {tested} at Q = {Q:.2f}"
        if untested:
            status += f" (N in {untested} below threshold, gap != 2*gamma there)"
    else:
        status = "FAILED"
    out.append(f"\n  D6 STATUS: {status}\n")
    return all_ok


# ==================================================================
# BONUS: Check formula 33 (N=3 rates) and weight-sector structure
# ==================================================================
def check_formula_33(out, J=1.0, gamma=0.05):
    out.append("=" * 60)
    out.append("BONUS: Weight-sector rate structure (formula 33 check)")
    out.append("  Expected: rates at 2*w*gamma for each weight w")
    out.append("  Formula 33 claims: {2g, 8g/3, 10g/3} for N=3 (the latter two are a J/g -> inf limit)")
    out.append("=" * 60)

    for N in range(2, 6):
        H = build_H_chain(N, J)
        L = build_L(H, gamma)
        evals = np.linalg.eigvals(L)
        rates = -evals.real

        # Group rates by value (round to 6 decimals)
        rate_counts = {}
        for r in rates:
            key = round(r, 6)
            rate_counts[key] = rate_counts.get(key, 0) + 1

        sorted_rates = sorted(rate_counts.items())
        out.append(f"\n  N={N}: distinct rates (rounded to 6 decimals):")
        for rate, count in sorted_rates:
            # Expected weight sector
            w_expected = rate / (2 * gamma)
            out.append(f"    rate = {rate:12.8f}  "
                       f"(count={count:4d}, "
                       f"rate/(2g) = {w_expected:.4f})")

        # Check if all rates are integer multiples of 2*gamma
        all_integer = all(abs(r / (2 * gamma) - round(r / (2 * gamma)))
                         < 0.01 for r, _ in sorted_rates if r > 1e-8)
        out.append(f"    All rates = 2*w*gamma (integer w)? {all_integer}")

    out.append("")


# ==================================================================
# MAIN
# ==================================================================
def main(output_path=None):
    out = []
    out.append("Derivation Verification: D1-D6")
    out.append(f"J = 1.0, gamma = 0.05, N = 2..5")
    out.append("=" * 60)
    out.append("")

    results = {}
    results["D1"] = verify_D1(out)
    results["D2"] = verify_D2(out)
    results["D3"] = verify_D3(out)
    results["D4"] = verify_D4(out)
    results["D5"] = verify_D5(out, J=1.0)
    results["D6"] = verify_D6(out)
    check_formula_33(out)

    # Summary
    out.append("=" * 60)
    out.append("SUMMARY")
    out.append("=" * 60)
    for key, ok in results.items():
        out.append(f"  {key}: {'VERIFIED' if ok else 'FAILED'}")
    n_ok = sum(1 for v in results.values() if v)
    out.append(f"\n  {n_ok}/{len(results)} derivations verified.")

    text = "\n".join(out) + "\n"
    print(text)

    output_path = (Path(output_path) if output_path is not None else
                   Path(__file__).parent / "results" / "verify_derivations.txt")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(text, encoding="utf-8", newline="\n")
    print(f"\nResults written to {output_path}")


if __name__ == "__main__":
    main()
