"""The measured generator of Samach et al. read through the repository's floating-point route.

Every number on experiments/THE_MEASURED_GENERATOR.md that comes from the transmon generators is printed by this
script, from the matrices the paper prints (simulations/results/measured_generator/samach_2021_printed.json, the
printed tokens copied unchanged). Conventions: basis |AB>, A the first tensor factor, sigma_minus = |0><1|; H in rad/us,
rates read as 1/us; the restricted fit carried in both readings of its unprinted normalization.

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


def readings(H, c_ops):
    L = lindbladian_general(H, c_ops)
    ev = np.linalg.eigvals(L)
    c0 = (np.trace(L) / 16).real
    complex_distance = spectrum_pairing_error(ev, -c0)
    real_distance = float(np.max(np.abs(np.sort(ev.real) - np.sort(2 * c0 - ev.real))))
    M = palindrome_residual(L, -c0, 2)
    V = recover_H_odd_from_M_anti(CHAIN, (M - PI @ M @ PI_INV) / 2, tol=np.inf)["fit_residual"]
    slow = sorted(-ev.real[(np.abs(ev.imag) < 1e-9) & (np.abs(ev) > 1e-9)])
    return dict(L=L, centre=c0, complex=complex_distance, real=real_distance, V=V, slow=slow)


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
    for label, H in (("Eq. (12), Hermitian part", (A12 + A12.conj().T) / 2), ("Eq. (33)", as_complex(H33))):
        zz = 4 * np.trace(np.kron(Z, Z) @ H).real / 4  # E11 - E10 - E01 + E00 = 4 h_ZZ, in rad/us
        print(f"ZZ shift from {label}: {zz:.4f} rad/us = {zz / (2 * np.pi) * 1000:.1f} kHz")

    print("\n== free fit (Eqs. 12, 29 to 32), rates as 1/us")
    free = {}
    for name, H in versions.items():
        r = readings(H, [np.sqrt(g) * J for g, J in zip(g_free, jumps)])
        free[name] = r
        print(f"   {name:17s} centre {r['centre']:.5f}  complex {r['complex']:.5f}  real {r['real']:.5f}  V {r['V']:.6f}"
              f"  slowest rates {np.round(r['slow'][:3], 5)}")

    print("\n== restricted fit (Eq. 33)")
    ops = [np.kron(Z, I2), np.kron(I2, Z), np.kron(SM, I2), np.kron(I2, SM), np.kron(SP, I2), np.kron(I2, SP)]
    for label, norm in (("normalized", True), ("bare", False)):
        c_ops = [np.sqrt(g) * (O / np.sqrt(np.trace(O @ O.conj().T).real) if norm else O) for g, O in zip(g_res, ops)]
        r = readings(as_complex(H33), c_ops)
        f = 0.5 if norm else 1.0
        closed = 2 * np.hypot(f * (g_res[2] - g_res[4]), f * (g_res[3] - g_res[5]))
        two_z = 2 * (g_res[0] + g_res[1]) * (0.25 if norm else 1.0)
        print(f"   {label:10s} centre {r['centre']:.5f}  complex {r['complex']:.5f} (twice the summed Z-light rate "
              f"{two_z:.5f})  real {r['real']:.5f}  V {r['V']:.6f} (closed form {closed:.6f})")
        print(f"              implied T1: A {1 / (f * (g_res[2] + g_res[4])):.1f} us, B {1 / (f * (g_res[3] + g_res[5])):.1f} us")
        if norm:
            restricted_L = r["L"]

    # no field commutes with either generator
    print("\n== fields against the generators, ||[L, ad F]|| / ||L||")
    fields = {"Z_A": np.kron(Z, I2), "Z_B": np.kron(I2, Z), "Z_A + Z_B": np.kron(Z, I2) + np.kron(I2, Z)}
    for gname, L in (("free (Hermitian part)", free["Hermitian part"]["L"]), ("restricted, normalized", restricted_L)):
        print("  ", gname, {k: round(float(np.linalg.norm(L @ ad(F) - ad(F) @ L) / np.linalg.norm(L)), 4)
                            for k, F in fields.items()})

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
    rate_lines = {"normalized": [Fraction(r) for r in rf["rates"]], "bare": [Fraction(r) for r in rf["rates"]]}
    for label, rates in rate_lines.items():
        s = 4000
        zA, zB, lA, lB, gA, gB = rates
        if label == "normalized":
            vals = [s * lA / 2, s * gA / 2, s * zA / 4, s * lB / 2, s * gB / 2, s * zB / 4]
        else:
            vals = [s * lA, s * gA, s * zA, s * lB, s * gB, s * zB]
        assert all(v.denominator == 1 for v in vals), vals
        v = [int(x) for x in vals]
        print(f"   {label}: 2 {','.join(terms)} {v[0]}/{v[1]}/{v[2]},{v[3]}/{v[4]}/{v[5]} loss+gain+Z")

    # what moves the complex distance: frames that differ by fields, exactly equivalent on the diagonal part of Eq. (33)
    print("\n== the diagonal part of Eq. (33) in three frames that differ by fields (complex, real-part distance)")
    c_norm = [np.sqrt(g) * O / np.sqrt(np.trace(O @ O.conj().T).real) for g, O in zip(g_res, ops)]
    H33c = as_complex(H33)
    h = {k: np.trace(np.kron(PAULI[k[0]], PAULI[k[1]]) @ H33c).real / 4 for k in ("ZI", "IZ", "ZZ")}
    for name, H in (("drive frame", h["ZI"] * np.kron(Z, I2) + h["IZ"] * np.kron(I2, Z) + h["ZZ"] * np.kron(Z, Z)),
                    ("resonant frame diag(0, 0, 0, zeta)", np.diag([0, 0, 0, 4 * h["ZZ"]]).astype(complex)),
                    ("ZZ alone", h["ZZ"] * np.kron(Z, Z))):
        r = readings(H, c_norm)
        print(f"   {name:36s} complex {r['complex']:.5f}  real {r['real']:.5f}")

    # the exchange entry of Eq. (12): what it carries
    print("\n== the |01><10| entry of Eq. (12):", versions["Hermitian part"][1, 2], "against Eq. (33):", H33c[1, 2])
    Hx = versions["Hermitian part"].copy()
    Hx[1, 2] = Hx[2, 1] = 0
    free_c = [np.sqrt(g) * J for g, J in zip(g_free, jumps)]
    for name, H in (("as printed", versions["Hermitian part"]), ("without that entry", Hx),
                    ("diagonal part only", np.diag(np.diag(versions["Hermitian part"])))):
        r = readings(H, free_c)
        print(f"   {name:20s} two slowest real rates {np.round(r['slow'][:2], 5)} /us,"
              f" times {np.round([1 / x for x in r['slow'][:2]], 1)} us")
    # the paper's delta(t) <= 0.2 for t <= 80 us (diamond norm without 1/2): a lower bound from random pure inputs
    from scipy.linalg import expm
    rng = np.random.default_rng(1)
    Lr = readings(H33c, c_norm)["L"]
    c_bare = [np.sqrt(g) * O for g, O in zip(g_res, ops)]
    for rlabel, rc in (("normalized", c_norm), ("bare", c_bare)):
        Lres = readings(H33c, rc)["L"]
        for name, H in (("as printed", versions["Hermitian part"]), ("without that entry", Hx)):
            Lf = readings(H, free_c)["L"]
            bounds = []
            for t in (2.0, 5.0, 20.0, 80.0):
                Ef, Er = expm(Lf * t), expm(Lres * t)
                best = 0.0
                for _ in range(400):
                    v = rng.normal(size=4) + 1j * rng.normal(size=4)
                    v /= np.linalg.norm(v)
                    rho = np.outer(v, v.conj()).reshape(-1)
                    diff = ((Ef - Er) @ rho).reshape(4, 4)
                    best = max(best, float(np.sum(np.abs(np.linalg.eigvalsh((diff + diff.conj().T) / 2)))))
                bounds.append(f"t = {t:g} us: {best:.3f}")
            print(f"   delta lower bound, free {name} against restricted ({rlabel}): " + ", ".join(bounds))
    print(f"   |exchange entry| ratio Eq. (12) / Eq. (33): {abs(versions['Hermitian part'][1, 2]) / abs(H33c[1, 2]):.2f}")

    # an upper bound on the same diamond norm, free of any solver: ||Tr_out |J|||_inf for the Hermiticity-preserving
    # difference of the two channels, J its Choi matrix (input (x) output); the maximum over a grid of t up to 80 us
    def diamond_upper(E):
        J = np.zeros((16, 16), dtype=complex)
        for i in range(4):
            for j in range(4):
                Eij = np.zeros((4, 4), dtype=complex)
                Eij[i, j] = 1
                out = (E @ Eij.reshape(-1)).reshape(4, 4)
                J += np.kron(Eij, out)
        w, U = np.linalg.eigh((J + J.conj().T) / 2)
        absJ = (U * np.abs(w)) @ U.conj().T
        red = np.einsum("aibi->ab", absJ.reshape(4, 4, 4, 4))
        return float(np.max(np.linalg.eigvalsh((red + red.conj().T) / 2)))
    grid = np.linspace(0.25, 80.0, 320)
    print(f"   upper bound read on a grid of {len(grid)} times from {grid[0]} to {grid[-1]} us")
    for rlabel, rc in (("normalized", c_norm), ("bare", c_bare)):
        Lres = readings(H33c, rc)["L"]
        for name, H in (("as printed", versions["Hermitian part"]), ("without that entry", Hx)):
            Lf = readings(H, free_c)["L"]
            ups = [diamond_upper(expm(Lf * t) - expm(Lres * t)) for t in grid]
            k = int(np.argmax(ups))
            print(f"   delta upper bound, free {name} against restricted ({rlabel}): max {ups[k]:.3f} at t = {grid[k]:.2f} us")

    # which part of the free fit's V is not net flux: strip L2 and L3 down to their sigma-plus-minus parts on B
    def sigma_pm_only(J):
        avg = (J[:2, :2] + J[2:, 2:]) / 2           # drop the dependence on A
        return np.kron(I2, np.array([[0, avg[0, 1]], [avg[1, 0], 0]]))  # drop the sigma_z (diagonal) part
    stripped = [jumps[0], sigma_pm_only(jumps[1]), sigma_pm_only(jumps[2]), jumps[3]]
    Ls = readings(versions["Hermitian part"], [np.sqrt(g) * J for g, J in zip(g_free, stripped)])["L"]
    out = (Ls @ (np.eye(4) / 4).reshape(-1)).reshape(4, 4)
    n = [np.trace(np.kron(Z, I2) @ out).real, np.trace(np.kron(I2, Z) @ out).real]
    Ms = palindrome_residual(Ls, -(np.trace(Ls) / 16).real, 2)
    Vs = recover_H_odd_from_M_anti(CHAIN, (Ms - PI @ Ms @ PI_INV) / 2, tol=np.inf)["fit_residual"]
    print(f"   free fit with L2, L3 stripped to their sigma-plus-minus parts on B: V {Vs:.6f}, net flux {2 * np.hypot(*n):.6f} /us")

    # the net flux read straight off L(1), beside V
    print("\n== net flux off L(1) per qubit, Tr(Z_l L(1/4)), and 2*sqrt(sum of squares)")
    for name, L in (("free", free["Hermitian part"]["L"]), ("restricted, normalized", Lr)):
        out = (L @ (np.eye(4) / 4).reshape(-1)).reshape(4, 4)
        n = [np.trace(np.kron(Z, I2) @ out).real, np.trace(np.kron(I2, Z) @ out).real]
        print(f"   {name:24s} {np.round(n, 5)}  {2 * np.hypot(*n):.5f} /us")
        if name == "free":
            print(f"   free fit: V minus net flux = {free['Hermitian part']['V'] - 2 * np.hypot(*n):.5f} /us")

    # the rates read as 2 pi x 1/us: V exactly 2 pi times, the distances not
    scaled = readings(versions["Hermitian part"], [np.sqrt(2 * np.pi) * c for c in free_c])
    base = free["Hermitian part"]
    print(f"\n== free fit with the rates times 2 pi: V ratio {scaled['V'] / base['V']:.10f}, complex distance ratio "
          f"{scaled['complex'] / base['complex']:.4f}, real-part distance ratio {scaled['real'] / base['real']:.4f}"
          f" (2 pi = {2 * np.pi:.10f})")

    # the verdict against a common scale s of the rates: Tr(Mc^3) = s (a s^2 + b) on both lines
    for label, norm in (("normalized", True), ("bare", False)):
        cs = [np.sqrt(g) * (O / np.sqrt(np.trace(O @ O.conj().T).real) if norm else O) for g, O in zip(g_res, ops)]

        def tr3(s_):
            L = lindbladian_general(H33c, [np.sqrt(s_) * c for c in cs])
            Mc = L - (np.trace(L) / 16) * np.eye(16)
            return np.trace(Mc @ Mc @ Mc).real
        f1, f2 = tr3(1.0), tr3(2.0)
        a = (f2 / 2 - f1) / 3
        b = f1 - a
        print(f"\n== Tr(Mc^3)(s) = s (a s^2 + b), {label} line: a/b = {a / b:.6e}, a > 0: {a > 0}, b > 0: {b > 0};"
              f" at s = 2 pi {tr3(2 * np.pi):.4e} against the form {2 * np.pi * (a * 4 * np.pi ** 2 + b):.4e}")

    t1 = d["table_1"]["T1_us"]
    cold = 2 * np.hypot(1 / float(t1["A"]), 1 / float(t1["B"]))
    vfree = free["Hermitian part"]["V"]
    print(f"\nTable 1: T1 {t1['A']} us (A), {t1['B']} us (B); 2*sqrt(1/T1A^2 + 1/T1B^2) = {cold:.5f} /us,"
          f" {cold / vfree:.3f} times the free fit's V")


if __name__ == "__main__":
    main()
