"""The measured generator of Samach et al. read through the repository's floating-point route, with the setting lines
and the odd centred trace of the restricted fit exact (sympy).

Every number in the body of experiments/verification/THE_MEASURED_GENERATOR.md that comes from the printed transmon generators is
printed by this script, those about the paper's Fig. 8 by measured_generator_samach_fig8.py, from the matrices the paper prints
(simulations/results/measured_generator/samach_2021_printed.json, the printed tokens copied unchanged).

Conventions: basis |AB>, A the first tensor factor, sigma_minus = |0><1|; H in rad/us, rates in 1/us; Eq. (12) by its
Hermitian part unless named; the free fit's jumps as printed (not renormalized); the restricted fit's operators normalized as two-qubit operators,
Tr(L L^dagger) = 1 over both qubits. The rate unit and that normalization are the readings the paper's Fig. 8
decides when read with the printed numbers (measured_generator_samach_fig8.py).

Run: python simulations/measured_generator_samach.py
"""
import json
import re
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
warnings.filterwarnings("ignore", message="ChainSystem\\(N=2\\)")
import framework as fw  # noqa: E402
from framework.diagnostics.f77_trichotomy import spectrum_pairing_error  # noqa: E402
from framework.diagnostics.f81_pi_decomposition import recover_H_odd_from_M_anti  # noqa: E402
from framework.lindblad import lindbladian_general, palindrome_residual  # noqa: E402
from framework.symmetry import build_pi_full  # noqa: E402

DATA = HERE / "results" / "measured_generator" / "samach_2021_printed.json"


def entry(tok):
    """A printed token such as '-0.019+0.004i', '0.000-0.703i' or '1.323' as an exact complex Fraction pair."""
    m = re.fullmatch(r"([+-]?\d*\.?\d+)([+-]\d*\.?\d+)i", tok)
    if m:
        return Fraction(m.group(1)), Fraction(m.group(2))
    m = re.fullmatch(r"([+-]?\d*\.?\d+)i", tok)
    if m:
        return Fraction(0), Fraction(m.group(1))
    return Fraction(tok), Fraction(0)


def exact(mat):
    return [[entry(t) for t in row] for row in mat]


def as_complex(ex):
    return np.array([[complex(float(a), float(b)) for a, b in row] for row in ex])


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
SM = np.array([[0, 1], [0, 0]], dtype=complex)
SP = SM.conj().T
PAULI = {"I": I2, "X": X, "Y": Y, "Z": Z}
CHAIN = fw.ChainSystem(N=2)
PI = build_pi_full(2)
PI_INV = np.linalg.inv(PI)


def v_of(L):
    """V: the norm of the part of L that the square of the mirror turns odd (the mirror-odd part of the palindrome
    residual M), left after the Hamiltonian commutators are projected out. That part drops the identity, so the
    residual is linear in L whatever centre is passed."""
    M = palindrome_residual(L, -(np.trace(L) / 16).real, 2)
    return recover_H_odd_from_M_anti(CHAIN, (M - PI @ M @ PI_INV) / 2, tol=np.inf)["fit_residual"]


def readings(H, c_ops):
    L = lindbladian_general(H, c_ops)
    ev = np.linalg.eigvals(L)
    c0 = (np.trace(L) / 16).real
    complex_distance = spectrum_pairing_error(ev, -c0)
    real_distance = float(np.max(np.abs(np.sort(ev.real) - np.sort(2 * c0 - ev.real))))
    floor = float(abs(2 * c0 - ev.real.min()))   # the 0 eigenvalue meets at best the reflection of the fastest real part
    slow = sorted(-ev.real[(np.abs(ev.imag) < 1e-9) & (np.abs(ev) > 1e-9)])
    return dict(L=L, centre=c0, complex=complex_distance, real=real_distance, floor=floor, V=v_of(L), slow=slow)


def mode_for(L, op, real_only=False):
    """The eigenvalue of L on whose mode the operator op has the largest weight, and that weight's share."""
    w, R = np.linalg.eig(L)
    wts = np.abs(np.linalg.solve(R, op.reshape(-1))) * np.linalg.norm(R, axis=0)
    if real_only:
        wts = np.where(np.abs(w.imag) < 1e-9, wts, 0)
    k = int(np.argmax(wts))
    return w[k], float(wts[k] / wts.sum())


def ad(F):
    return -1j * (np.kron(F, np.eye(4)) - np.kron(np.eye(4), F.T))


def main():
    d = json.load(open(DATA, encoding="utf-8"))
    ff, rf = d["free_fit"], d["restricted_fit"]
    H12 = exact(ff["H_eq12"])
    H33 = exact(rf["H_eq33"])
    jumps = [as_complex(exact(J)) for J in ff["jumps_eq29_to_32"]]
    g_free = [float(Fraction(r)) for r in ff["rates"]]
    g_res = [float(Fraction(r)) for r in rf["rates"]]

    # the printed H of Eq. (12): its one non-Hermitian pair, and the three ways to read it
    A12 = as_complex(H12)
    bad = [(i, j) for i in range(4) for j in range(i + 1, 4) if abs(A12[i, j] - A12[j, i].conj()) > 1e-12]
    print("Eq. (12) non-Hermitian pairs (0-based):", bad, "entries", [A12[i, j] for i, j in bad])
    assert np.allclose(as_complex(H33), as_complex(H33).conj().T), "Eq. (33) is Hermitian as printed"
    upper, lower = A12.copy(), A12.copy()
    for i, j in bad:
        upper[j, i] = upper[i, j].conj()
        lower[i, j] = lower[j, i].conj()
    versions = {"Hermitian part": (A12 + A12.conj().T) / 2, "upper entry kept": upper, "lower entry kept": lower}
    print("Tr(L L^dagger) of the free jumps:", [round(float(np.trace(J @ J.conj().T).real), 4) for J in jumps])
    toks = [t for M in [ff["H_eq12"], rf["H_eq33"]] + ff["jumps_eq29_to_32"] for row in M for t in row]
    toks += ff["rates"] + rf["rates"]
    odd = [t for t in toks if any(len(x.split(".")[1]) != 3 for x in re.findall(r"\d*\.\d+", t))]
    print(f"printed tokens with other than three decimals: {len(odd)} of {len(toks)} ({', '.join(odd)})")
    for label, H in (("Eq. (12), Hermitian part", (A12 + A12.conj().T) / 2), ("Eq. (33)", as_complex(H33))):
        zz = 4 * np.trace(np.kron(Z, Z) @ H).real / 4  # E11 - E10 - E01 + E00 = 4 h_ZZ, in rad/us
        dev_khz = float(d["zz_shift_kHz"]["from_device_parameters"])
        print(f"ZZ shift from {label}: {zz:.4f} rad/us = {zz / (2 * np.pi) * 1000:.1f} kHz,"
              f" {100 * (1 - zz / (2 * np.pi) * 1000 / dev_khz):.1f} % below the {dev_khz:.0f} kHz from the device parameters")
    # the paper's Eq. (34) with Table 1's device parameters, its sign kept: w_zz = 2g^2/(D - eta_B) + 2g^2/(-D - eta_A)
    t1d = d["table_1"]
    dlt = 1000 * (float(t1d["idling_frequency_GHz"]["A"]) - float(t1d["idling_frequency_GHz"]["B"]))   # MHz
    gg, eA, eB = float(t1d["coupling_g_MHz"]), float(t1d["anharmonicity_MHz"]["A"]), float(t1d["anharmonicity_MHz"]["B"])
    wzz = 2 * gg ** 2 / (dlt - eB) + 2 * gg ** 2 / (-dlt - eA)
    print(f"Eq. (34) with Table 1's device parameters, sign kept: {1000 * wzz:.1f} kHz (the paper prints"
          f" {dev_khz:.0f}); the printed H gives E11 - E10 - E01 + E00 > 0 under drho/dt = -i[H, rho]")

    print("\n== free fit (Eqs. 12, 29 to 32), rates as 1/us")
    free = {}
    for name, H in versions.items():
        r = readings(H, [np.sqrt(g) * J for g, J in zip(g_free, jumps)])
        free[name] = r
        print(f"   {name:17s} centre {r['centre']:.5f}  complex {r['complex']:.5f}  real {r['real']:.5f}"
              f" (floor |2 centre - min Re lambda| {r['floor']:.5f})  V {r['V']:.6f}  slowest rates {np.round(r['slow'][:3], 5)}")

    renorm = [J / np.sqrt(np.trace(J @ J.conj().T).real) for J in jumps]
    rn = readings((A12 + A12.conj().T) / 2, [np.sqrt(g) * J for g, J in zip(g_free, renorm)])
    print(f"   free jumps renormalized to Tr(L L^dagger) = 1: centre {rn['centre']:.5f}  real {rn['real']:.5f}"
          f"  V {rn['V']:.6f}  slowest rates {np.round(rn['slow'][:2], 5)}")

    print("\n== restricted fit (Eq. 33), operators normalized as two-qubit operators, Tr(L L^dagger) = 1 over both qubits")
    ops = [np.kron(Z, I2), np.kron(I2, Z), np.kron(SM, I2), np.kron(I2, SM), np.kron(SP, I2), np.kron(I2, SP)]
    c_norm = [np.sqrt(g) * O / np.sqrt(np.trace(O @ O.conj().T).real) for g, O in zip(g_res, ops)]
    r = readings(as_complex(H33), c_norm)
    closed = 2 * np.hypot(0.5 * (g_res[2] - g_res[4]), 0.5 * (g_res[3] - g_res[5]))
    two_z = 2 * (g_res[0] + g_res[1]) * 0.25
    print(f"   centre {r['centre']:.5f}  complex {r['complex']:.5f} (twice the summed Z-light rate {two_z:.5f})"
          f"  real {r['real']:.5f} (floor |2 centre - min Re lambda| {r['floor']:.5f})  V {r['V']:.6f} (closed form {closed:.6f})")
    restricted_L = r["L"]
    # the real-part distance as a readback: per qubit a = G_down + G_up (1/T1), g = a/2 + 2 b (1/T2), b the Z-light rate
    a_q = [0.5 * (g_res[2] + g_res[4]), 0.5 * (g_res[3] + g_res[5])]
    b_q = [0.25 * g_res[0], 0.25 * g_res[1]]
    g_q = [a_q[i] / 2 + 2 * b_q[i] for i in range(2)]
    print(f"   T2 <= T1 on both qubits: {all(g_q[i] >= a_q[i] for i in range(2))};"
          f" half the summed total rates (G_down + G_up), (a_A + a_B)/2 = {(a_q[0] + a_q[1]) / 2:.5f} /us")
    for label, H in (("H dropped", np.zeros((4, 4), dtype=complex)),
                     ("only the diagonal of Eq. (33) kept", np.diag(np.diag(as_complex(H33))))):
        rd = readings(H, c_norm)["real"]
        print(f"   the restricted dissipators with {label}: real-part distance {rd:.8f} /us; Eq. (33) whole adds"
              f" {r['real'] - rd:.5f}")

    # relaxation and coherence times off the eigenvalues, beside the closed forms and Table 1
    print("\n== times off the eigenvalues: T1 the real mode carrying most of Z_l, T2 the mode carrying most of the"
          " qubit's coherence with the other qubit in |0> (weight shares in brackets)")
    P0 = np.diag([1.0, 0.0]).astype(complex)
    t1t = d["table_1"]
    faster = []
    for name, L in (("free (Hermitian part)", free["Hermitian part"]["L"]), ("restricted", restricted_L)):
        parts = []
        for q, zop, cop in (("A", np.kron(Z, I2), np.kron(SP, P0)), ("B", np.kron(I2, Z), np.kron(P0, SP))):
            l1, s1 = mode_for(L, zop, real_only=True)
            l2, s2 = mode_for(L, cop)
            parts.append(f"{q}: T1 {-1 / l1.real:.2f} us ({s1:.2f}), T2 {-1 / l2.real:.2f} us ({s2:.2f})")
            faster.append(100 * (float(t1t["T2_Ramsey_us"][q]) * -l2.real - 1))
        print(f"   {name:22s} " + "; ".join(parts))
    print(f"   coherence rates off the eigenvalues against Table 1's Ramsey times: faster by"
          f" {', '.join(f'{x:.0f}' for x in faster)} % (free A, B; restricted A, B)")
    print(f"   restricted, closed forms: T1 A {1 / a_q[0]:.2f} us, B {1 / a_q[1]:.2f} us; T2 A {1 / g_q[0]:.2f} us,"
          f" B {1 / g_q[1]:.2f} us; T2 with the other qubit's gain added (the ZZ splitting turns it into dephasing):"
          f" A {1 / (g_q[0] + 0.5 * g_res[5]):.2f} us, B {1 / (g_q[1] + 0.5 * g_res[4]):.2f} us")
    print(f"   Table 1 (other estimator, other data): T1 A {t1t['T1_us']['A']} us, B {t1t['T1_us']['B']} us;"
          f" Ramsey T2 A {t1t['T2_Ramsey_us']['A']} us, B {t1t['T2_Ramsey_us']['B']} us")
    for label, lf, zf, u in (("one-qubit normalized", 1.0, 0.5, 1.0), ("bare", 1.0, 1.0, 1.0),
                             ("rates read as 2 pi/us", 0.5, 0.25, 2 * np.pi)):
        aa = [u * lf * (g_res[2] + g_res[4]), u * lf * (g_res[3] + g_res[5])]
        bb = [u * zf * g_res[0], u * zf * g_res[1]]
        print(f"   restricted, {label} (excluded by Fig. 8, read with the printed numbers), closed forms: T1 A"
              f" {1 / aa[0]:.1f} us, B {1 / aa[1]:.1f} us; T2 A {1 / (aa[0] / 2 + 2 * bb[0]):.1f} us,"
              f" B {1 / (aa[1] / 2 + 2 * bb[1]):.1f} us")
    # a second route for the normalization: the free fit's jumps weighed on the restricted fit's operators, normalized
    # as two-qubit operators (orthonormal), sum_j gamma_j |<O_k, L_j>|^2, beside the printed rates
    O2q = [O / np.sqrt(np.trace(O @ O.conj().T).real) for O in ops]
    wts = [sum(g * abs(np.trace(O.conj().T @ J)) ** 2 for g, J in zip(g_free, jumps)) for O in O2q]
    print(f"   the free fit's weights on these six operators: {', '.join(f'{x:.4f}' for x in wts)} against the printed"
          f" rates {', '.join(rf['rates'])}; normalized as one-qubit operators the restricted fit's would be twice those"
          f" rates, bare operators twice (sigma) and four times (Z)")
    # the two normalizations Fig. 8 excludes, on the second route, for the verdict's robustness
    c_one = [np.sqrt(g) * (O / np.sqrt(2) if k < 2 else O) for k, (g, O) in enumerate(zip(g_res, ops))]
    c_bare = [np.sqrt(g) * O for g, O in zip(g_res, ops)]
    for label, cs in (("one-qubit normalized", c_one), ("bare", c_bare)):
        rr = readings(as_complex(H33), cs)
        print(f"   {label} (excluded by Fig. 8, read with the printed numbers): centre {rr['centre']:.5f}  real {rr['real']:.5f}  V {rr['V']:.6f}")

    # no field commutes with either generator
    print("\n== fields against the generators, ||[L, ad F]|| / ||L||")
    fields = {"Z_A": np.kron(Z, I2), "Z_B": np.kron(I2, Z), "Z_A + Z_B": np.kron(Z, I2) + np.kron(I2, Z)}
    for gname, L in (("free (Hermitian part)", free["Hermitian part"]["L"]), ("restricted", restricted_L)):
        print("  ", gname, {k: round(float(np.linalg.norm(L @ ad(F) - ad(F) @ L) / np.linalg.norm(L)), 4)
                            for k, F in fields.items()})
        Mf = np.column_stack([(L @ ad(F) - ad(F) @ L).reshape(-1) for F in (fields["Z_A"], fields["Z_B"])])
        print(f"   {gname}: smallest over every field h_A Z_A + h_B Z_B with h_A^2 + h_B^2 = 1:"
              f" {np.linalg.svd(Mf, compute_uv=False).min() / np.linalg.norm(L):.4f}")

    # L1 and L4 as printed: close to Z dephasing and to sigma-minus with some sigma-plus on A
    t1_, t4_ = ff["jumps_eq29_to_32"][0], ff["jumps_eq29_to_32"][3]
    keep4 = {(0, 2), (1, 3), (2, 0), (3, 1)}
    rest1 = max(abs(jumps[0][i, j]) for i in range(4) for j in range(4) if i != j)
    rest4 = max(abs(jumps[3][i, j]) for i in range(4) for j in range(4) if (i, j) not in keep4)
    print(f"\n== L1 and L4 as printed: L1 diagonal {[t1_[i][i] for i in range(4)]}, off the diagonal at most {rest1:.4f};"
          f" L4, sigma_minus on A at (0,2), (1,3): {t4_[0][2]}, {t4_[1][3]}; sigma_plus on A at (2,0), (3,1):"
          f" {t4_[2][0]}, {t4_[3][1]}; elsewhere at most {rest4:.4f}")

    # the free jumps on B depend on A's state
    print("\n== blocks of L2 and L3 for A at 0 and at 1")
    for k in (1, 2):
        J = jumps[k]
        b0, b1 = J[:2, :2], J[2:, 2:]
        print(f"   L{k + 1}: ||B0 - B1||/||B0|| = {np.linalg.norm(b0 - b1) / np.linalg.norm(b0):.4f}, largest relative "
              f"entry change {np.max(np.abs(b0 - b1) / np.maximum(np.abs(b0), 1e-12)):.3f}")

    # the restricted fit into the setting line, exactly at scale 4000
    print("\n== setting lines (scale 4000, nothing rounded)")
    terms = []
    for a in "IXYZ":
        for b in "IXYZ":
            if a + b == "II":
                continue
            P = np.kron(PAULI[a], PAULI[b])
            c = Fraction(0)
            for i in range(4):
                for j in range(4):
                    pr, pi_ = P[j, i].real, P[j, i].imag
                    hr, hi = H33[i][j]
                    c += Fraction(pr).limit_denominator(1) * hr - Fraction(pi_).limit_denominator(1) * hi
            c /= 4
            v = c * 4000
            assert v.denominator == 1, (a + b, c)
            if v:
                terms.append(f"{a}{b}:{v.numerator}")
    s = 4000
    zA, zB, lA, lB, gA, gB = [Fraction(r) for r in rf["rates"]]
    normalized = [s * lA / 2, s * gA / 2, s * zA / 4, s * lB / 2, s * gB / 2, s * zB / 4]   # D[O/|O|] = D[O]/Tr(O O^dagger)
    # the two normalizations Fig. 8 excludes, for the verdict's robustness: one-qubit operators normalized, and bare
    one_qubit = [s * lA, s * gA, s * zA / 2, s * lB, s * gB, s * zB / 2]
    bare = [s * lA, s * gA, s * zA, s * lB, s * gB, s * zB]
    for label, vals in (("two-qubit normalized", normalized), ("one-qubit normalized", one_qubit), ("bare", bare)):
        assert all(v.denominator == 1 for v in vals), vals
        v = [int(x) for x in vals]
        print(f"   {label}: 2 {','.join(terms)} {v[0]}/{v[1]}/{v[2]},{v[3]}/{v[4]}/{v[5]} loss+gain+Z")

    # the verdict against a common scale s of the rates, exactly: with M_c = L_H + s D_c (D_c the dissipator shifted by its
    # centre), Tr(M_c^3)(s) = Tr(L_H^3) + 3 s Tr(L_H^2 D_c) + 3 s^2 Tr(L_H D_c^2) + s^3 Tr(D_c^3), on all three lines
    import sympy as sp
    from sympy.physics.quantum import TensorProduct as TP
    Hs = sp.Matrix(4, 4, lambda i, j: sp.Rational(H33[i][j][0]) + sp.I * sp.Rational(H33[i][j][1]))
    I2s, I4s, Zs, SMs = sp.eye(2), sp.eye(4), sp.diag(1, -1), sp.Matrix([[0, 1], [0, 0]])
    opss = [TP(Zs, I2s), TP(I2s, Zs), TP(SMs, I2s), TP(I2s, SMs), TP(SMs.T, I2s), TP(I2s, SMs.T)]
    LHs = -sp.I * (TP(Hs, I4s) - TP(I4s, Hs.T))
    rates_s = [sp.Rational(Fraction(x)) for x in rf["rates"]]
    for label, fac in (("two-qubit normalized", [sp.Rational(1, 4)] * 2 + [sp.Rational(1, 2)] * 4),
                       ("one-qubit normalized", [sp.Rational(1, 2)] * 2 + [1] * 4), ("bare", [1] * 6)):
        Ds = sp.zeros(16, 16)
        for f_, g_, O in zip(fac, rates_s, opss):
            OdO = O.H * O
            Ds += f_ * g_ * (TP(O, O.conjugate()) - (TP(OdO, I4s) + TP(I4s, OdO.T)) / 2)
        Dc = Ds - (Ds.trace() / 16) * sp.eye(16)
        t0, t1, t2, t3 = [sp.expand(x) for x in ((LHs ** 3).trace(), 3 * (LHs * LHs * Dc).trace(),
                                                 3 * (LHs * Dc * Dc).trace(), (Dc ** 3).trace())]
        assert t0 == 0 and t2 == 0 and t1 > 0 and t3 > 0, (label, t0, t1, t2, t3)
        print(f"   Tr(Mc^3)(s), {label}, exact: {t1} s + {t3} s^3 (= {float(t1):.6f} s + {float(t3):.4e} s^3; the"
              f" constant and s^2 terms are exactly 0)")

    # the numerical-range bound, read through the letters, for every Hermitian H: -i[H, .] is skew-adjoint, so Re lambda >= lambda_min of the dissipator's
    # self-adjoint part (F172 section 4); per qubit the letters X, Y sit at -(a/2 + 2b) and the I-Z block, the loss's
    # arrow of weight d = G_down - G_up, at (-a +- sqrt(a^2 + d^2))/2; the partner of the eigenvalue 0 sits at twice the centre
    print("\n== the numerical-range bound through the letters, for every Hermitian H, with the centre c0 = Tr L/16:"
          " Re lambda - 2 c0 >= lambda_min(self-adjoint part of the dissipator) - 2 c0")
    d_q = [0.5 * (g_res[2] - g_res[4]), 0.5 * (g_res[3] - g_res[5])]
    m_q = [min(a_q[i] / 2, (a_q[i] + 4 * b_q[i] - np.hypot(a_q[i], d_q[i])) / 2) for i in range(2)]
    need = [(np.hypot(a_q[i], d_q[i]) - a_q[i]) / 4 for i in range(2)]
    print(f"   restricted, per qubit: margin {m_q[0]:.5f}, {m_q[1]:.5f} /us, sum {sum(m_q):.5f} /us; the margin is positive"
          f" while b > (sqrt(a^2 + d^2) - a)/4 = {need[0]:.5f}, {need[1]:.5f}, and equals a/2 = 1/(2 T1) while"
          f" b >= sqrt(a^2 + d^2)/4 = {np.hypot(a_q[0], d_q[0]) / 4:.5f}, {np.hypot(a_q[1], d_q[1]) / 4:.5f};"
          f" b = {b_q[0]:.5f}, {b_q[1]:.5f}")
    for label, lf, zf, u in (("one-qubit normalized", 1.0, 0.5, 1.0), ("bare", 1.0, 1.0, 1.0),
                             ("rates read as 2 pi/us", 0.5, 0.25, 2 * np.pi),
                             ("one-qubit normalized, rates read as 2 pi/us", 1.0, 0.5, 2 * np.pi),
                             ("bare, rates read as 2 pi/us", 1.0, 1.0, 2 * np.pi)):
        aa = [u * lf * (g_res[2] + g_res[4]), u * lf * (g_res[3] + g_res[5])]
        dd = [u * lf * (g_res[2] - g_res[4]), u * lf * (g_res[3] - g_res[5])]
        bb = [u * zf * g_res[0], u * zf * g_res[1]]
        mm = sum(min(aa[i] / 2, (aa[i] + 4 * bb[i] - np.hypot(aa[i], dd[i])) / 2) for i in range(2))
        print(f"   restricted, {label} (excluded by Fig. 8, read with the printed numbers): margin {mm:.5f} /us")
    rng_h = np.random.default_rng(5)
    for name, c_ops, H_pr in (("restricted", c_norm, as_complex(H33)),
                              ("free", [np.sqrt(g) * J for g, J in zip(g_free, jumps)], versions["Hermitian part"])):
        D0 = lindbladian_general(np.zeros((4, 4), dtype=complex), c_ops)
        cc = (np.trace(D0) / 16).real
        margin = float(np.linalg.eigvalsh((D0 + D0.conj().T) / 2).min() - 2 * cc)
        gaps = []
        for H in [np.zeros((4, 4), dtype=complex), H_pr]:
            ev = np.linalg.eigvals(lindbladian_general(H, c_ops))
            gaps.append(float(ev.real.min() - 2 * cc))
        lowest = np.inf
        for _ in range(3000):
            G = rng_h.normal(size=(4, 4)) + 1j * rng_h.normal(size=(4, 4))
            ev = np.linalg.eigvals(lindbladian_general(10 ** rng_h.uniform(-3, 2) * (G + G.conj().T) / 2, c_ops))
            lowest = min(lowest, float(ev.real.min() - 2 * cc))
        assert lowest >= margin - 1e-9 and min(gaps) >= margin - 1e-9, (name, margin, lowest, gaps)
        if name == "restricted":   # the closed form per qubit and the eigensolver on the self-adjoint part, two routes
            assert abs(margin - sum(m_q)) < 1e-12, (margin, sum(m_q))
        print(f"   {name}: margin {margin:.7f} /us; Re lambda_min - 2 c0 at H = 0 {gaps[0]:.5f}, with the printed H"
              f" {gaps[1]:.5f}, over 3000 random H (scaled 1e-3 to 1e2) at least {lowest:.5f}")

    # what moves the complex distance: frames that differ by fields, exactly equivalent on the diagonal part of Eq. (33)
    print("\n== the diagonal part of Eq. (33) in three frames that differ by fields (complex, real-part distance)")
    H33c = as_complex(H33)
    h = {k: np.trace(np.kron(PAULI[k[0]], PAULI[k[1]]) @ H33c).real / 4 for k in ("ZI", "IZ", "ZZ")}
    for name, H in (("drive frame", h["ZI"] * np.kron(Z, I2) + h["IZ"] * np.kron(I2, Z) + h["ZZ"] * np.kron(Z, Z)),
                    ("resonant frame diag(0, 0, 0, zeta)", np.diag([0, 0, 0, 4 * h["ZZ"]]).astype(complex)),
                    ("ZZ alone", h["ZZ"] * np.kron(Z, Z))):
        r = readings(H, c_norm)
        print(f"   {name:36s} complex {r['complex']:.5f}  real {r['real']:.5f}")

    # the exchange entry of Eq. (12): what it carries
    print("\n== the |01><10| entry of Eq. (12):", versions["Hermitian part"][1, 2],
          f"({abs(versions['Hermitian part'][1, 2]) / (2 * np.pi) * 1000:.1f} kHz) against Eq. (33):", H33c[1, 2])
    Hx = versions["Hermitian part"].copy()
    Hx[1, 2] = Hx[2, 1] = 0
    free_c = [np.sqrt(g) * J for g, J in zip(g_free, jumps)]
    for name, H in (("as printed", versions["Hermitian part"]), ("without that entry", Hx)):
        r = readings(H, free_c)
        print(f"   {name:20s} two slowest real rates {np.round(r['slow'][:2], 5)} /us,"
              f" times {np.round([1 / x for x in r['slow'][:2]], 1)} us")

    # which part of the free fit's V is not net flux: strip L2 and L3 down to their sigma-plus-minus parts on B
    def sigma_pm_only(J):
        avg = (J[:2, :2] + J[2:, 2:]) / 2           # drop the dependence on A
        return np.kron(I2, np.array([[0, avg[0, 1]], [avg[1, 0], 0]]))  # drop the sigma_z (diagonal) part
    stripped = [jumps[0], sigma_pm_only(jumps[1]), sigma_pm_only(jumps[2]), jumps[3]]
    Ls = readings(versions["Hermitian part"], [np.sqrt(g) * J for g, J in zip(g_free, stripped)])["L"]
    out = (Ls @ (np.eye(4) / 4).reshape(-1)).reshape(4, 4)
    n = [np.trace(np.kron(Z, I2) @ out).real, np.trace(np.kron(I2, Z) @ out).real]
    Vs = v_of(Ls)
    print(f"   free fit with L2, L3 stripped to their sigma-plus-minus parts on B and their dependence on A dropped:"
          f" V {Vs:.6f}, net flux {2 * np.hypot(*n):.6f} /us")
    # the residual is linear in L, so it splits: the stripped generator's plus the rest's; D[J] is quadratic in J, so
    # the rest holds the stripped pieces as jumps of their own and the cross terms with the kept sigma-plus-minus parts
    Vf, Vd = free["Hermitian part"]["V"], v_of(free["Hermitian part"]["L"] - Ls)
    alone = lindbladian_general(np.zeros((4, 4), dtype=complex),
                                [np.sqrt(g_free[k]) * (jumps[k] - stripped[k]) for k in (1, 2)])
    print(f"   the rest of the free fit's residual: norm {Vd:.6f} /us, cosine with the stripped generator's residual"
          f" {(Vf ** 2 - Vs ** 2 - Vd ** 2) / (2 * Vs * Vd):.4f}; V rises by {Vf - Vs:.4f} over the stripped generator's;"
          f" the stripped pieces as jumps of their own give {v_of(alone):.4f}, the cross terms"
          f" {v_of(free['Hermitian part']['L'] - Ls - alone):.4f}")

    # the net flux read straight off L(1), beside V
    print("\n== net flux off L(1) per qubit, Tr(Z_l L(1/4)), and 2*sqrt(sum of squares)")
    for name, L in (("free", free["Hermitian part"]["L"]), ("restricted", restricted_L)):
        out = (L @ (np.eye(4) / 4).reshape(-1)).reshape(4, 4)
        n = [np.trace(np.kron(Z, I2) @ out).real, np.trace(np.kron(I2, Z) @ out).real]
        print(f"   {name:24s} {np.round(n, 5)}  {2 * np.hypot(*n):.5f} /us")
        if name == "free":
            print(f"   free fit: V minus net flux = {free['Hermitian part']['V'] - 2 * np.hypot(*n):.5f} /us")


if __name__ == "__main__":
    main()
