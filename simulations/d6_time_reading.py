"""D6: what the time t_D6 = N·ln(4)/(2γ) is, read against runs.

D06_SPECTRAL_GAP states, above the coupling threshold Q*_gap(N), the gap 2γ and
beside it the time ln(4^N)/gap. This script reads that time:

  * it is the time at which e^(−gap·t) has fallen to 4^(−N), one part in the
    number of modes (arithmetic, printed);
  * how far a run is from its long-time state at that time, as the trace
    distance T(t) = ½·‖ρ(t) − ρ_∞‖₁, ρ_∞ the start's Hilbert-Schmidt-orthogonal
    projection onto span{P_w} (the popcount-sector projectors, the kernel);
  * a bound for EVERY start at once,
        T(t) ≤ ½·2^(N/2)·‖e^(tL) − P‖,
    ‖·‖ the operator norm on Hilbert-Schmidt space and P the orthogonal
    projector onto span{P_w}: ρ(t) − ρ_∞ = (e^(tL) − P)(ρ₀ − ρ_∞) because
    e^(tL) and P both fix ρ_∞, ‖ρ₀ − ρ_∞‖₂ ≤ 1, and ‖A‖₁ ≤ 2^(N/2)·‖A‖₂; the norm
    is never below e^(−gap·t), e^(λt) being an eigenvalue of e^(tL) − P for every
    eigenvalue λ ≠ 0 of L (P kills its eigenvector, the kernels of L and of L†
    being the same). The inequality is proved; its value here is a
    floating-point one, which is why this script calls it a bound and not a
    certificate (docs/GLOSSARY.md keeps "certified" for exact or outward-rounded
    arithmetic);
  * a search over pure starts by alternating maximisation, a lower bound on
    the worst start and no more: T(ρ) = ½·max Tr(U·E(ρ)) over Hermitian U with
    ‖U‖ ≤ 1, attained at U = sign(E(ρ)), and for that U the best pure start is
    the top eigenvector of E†(U), so T does not fall from sweep to sweep and
    every value printed is the T of an actual start;
  * one start in exact arithmetic: |+⟩^N on the Heisenberg chain commutes with
    H along its whole run (experiments/gamma/K_DOSIMETRY.md), ρ(t) = ⊗(I + g·X)/2 with
    g = e^(−2γt), and its trace distance to I/2^N is the total variation
    between N coins of bias g and N fair ones.

Conventions: H = J·Σ(XX + YY + ZZ) (Heisenberg) or J·Σ(XX + YY) (XY) on the
open chain, Pauli-J units as in D06; Z dephasing at rate γ = 1 on every site;
Q = J/γ. The thresholds are six-decimal values: the Heisenberg row is D06's,
the XY row that of compute/MirrorWorld/Formulas.cs and
simulations/spectral/absorption_ladder_regimes.py (D06 prints it to four decimals).

A second bound is taken block by block, the smaller of the first two near the
threshold (the gate prints all three). L keeps the popcounts of ket and bra, so
E = e^(tL) − P is block-diagonal over (a, b). Take a pure start with sector
weights p_a, and C_a = C(N, a). A diagonal block (a, a) adds at most
½·p_a·‖E_aa‖·√(C_a − 1) to T (E kills P_a, ‖χχ† − P_a/C_a‖₂ = √(1 − 1/C_a),
and ‖A‖₁ ≤ √C_a·‖A‖₂ on a C_a × C_a block). A pair of blocks (a, b), (b, a)
adds at most √(p_a·p_b)·√min(C_a, C_b)·‖E_ab‖ (the start's block has rank one
and norm √(p_a·p_b), its image rank at most min(C_a, C_b); the two blocks of a
pair are adjoint, L keeping Hermiticity, so their norms agree and together
they add the block's trace norm to T). With q_a = √p_a the sum is the
quadratic form qᵀKq of the symmetric matrix
    K_aa = ½·‖E_aa‖·√(C_a − 1),   K_ab = ½·√min(C_a, C_b)·‖E_ab‖,
so for every pure start and, T being convex in the start, for every start,
    T ≤ λ_max(K).

A third bound reads the Choi matrix of E = e^(tL) − P,
    J = Σ_ij E(|i⟩⟨j|) ⊗ |i⟩⟨j|   (output factor first).
E(ρ₀) = ρ(t) − ρ_∞ is Hermitian and traceless, so T = max Tr(M·E(ρ₀)) over 0 ≤ M ≤ I,
and Tr(M·E(ρ₀)) = Tr((M ⊗ ρ₀ᵀ)·J). For any Z ⪰ 0 with Z ⪰ J, M ⊗ ρ₀ᵀ ⪰ 0 gives
Tr((M ⊗ ρ₀ᵀ)·J) ≤ Tr((M ⊗ ρ₀ᵀ)·Z) ≤ Tr((I ⊗ ρ₀ᵀ)·Z) = Tr(ρ₀ᵀ·Tr_out Z), hence
    T ≤ λ_max(Tr_out Z).
The least such value is half the diamond norm of E, a difference of two channels (P is one,
ρ ↦ Σ_w Tr(P_w ρ)·P_w/C_w with C_w = C(N, w)), the dual side of Watrous' semidefinite
program, the one simulations/measured_generator_samach_fig8.py runs, by Watrous' duality and
not derived here; since E annihilates the trace of every operator (both channels keep it), it
bounds starts entangled with an ancilla as well. Z = J₊, the positive part of J, needs no
solver and is taken at every scan point. Where it leaves 1/100 undecided the program is
solved, and a solver is needed there; on the full space at N = 4 (a matrix variable of 256
rows) it ran out of memory on the machine it was written on. J vanishes
exactly off the pairs (a, i) of output and input configurations with equal popcount (E keeps
the popcounts of ket and bra), C(2N, N) of them; averaging Z over e^(iθ(n_out − n_in)),
which fixes J, keeps Z ⪰ 0 and Z ⪰ J and does not raise λ_max(Tr_out Z), and the part of
the average off those pairs can be dropped, so the program runs on them. Its answer is then
embedded and read on the full space as a point like J₊: shifted by a multiple of the identity
until Z − J and Z have no negative eigenvalue, with a margin of SHIFT_C·eps·‖Z‖₂ for the
eigensolver, both smallest eigenvalues recomputed after the shift, and λ_max(Tr_out Z) read.
The solver's own value is never used.

Where the threshold is a defective point (N = 2 on both chains, N = 3 on the XY
chain; docs/GLOSSARY.md on the XY gap threshold), the norm at the threshold
itself is compared with that of the 2×2 block of the N = 2 hand formula,
e^(−x)·M with M = [[1 + x, x], [−x, 1 − x]] and x = 2γt. The larger singular
value σ of M obeys σ − 1/σ = 2x (the trace of MᵀM is 2 + 4x², its determinant
1), so σ = x + √(1 + x²) and the block's norm is σ·e^(−x).

Exact parts run in integers and Fractions and are compared exactly; the dose
table is a float bisection on the exact coin formula. A float value is compared
with an exact one within the tolerance C·eps·t·‖L‖₂, C = 64, the scale of expm's
backward error. That is neither a proven bound on the computed value nor a law
of its error: the measured ratios are printed and do not follow t·‖L‖₂, and
two controls print by how many tolerances they miss. The smallest
nonzero decay rate is held to 2γ within 1e4·eps·‖L‖₂ at every scan point and
held BELOW 2γ by more than the same amount at 0.9999 times each threshold:
just above a threshold the rate is 2γ within that tolerance, just below it is
under 2γ by more than it, one part in 10⁴ to either side; both measured ratios
are printed. The kernel
rates are those within the same 1e4·eps·‖L‖₂ of zero.

What the checks are. The two bounds are tied to their proved forms where a
closed form exists, at the defective threshold: there the norm is compared
with σ·e^(−x), σ = x + √(1 + x²), and at N = 2 the block bound with λ_max of
the K written from σ·e^(−x), e^(−x) and e^(−2x) (the blocks with one
disagreement hold e^(−2γt), the cell with two e^(−4γt)), and bound_every_start
with ½·2^(N/2)·σ·e^(−x), all three within the tolerance. Away from it the check that the search is never above any of the three bounds is loose:
a prefactor wrong by a small factor leaves it green. The third bound is tied to a start: at
N = 2 and 1.0001 times the threshold the program's point and the search's start both round
up to the same five decimals (Z = J₊ alone is about 1% above them there), so a third
bound low or high by one part in 10⁴ there turns that check red. J is symmetric under the
exchange of its two factors here (H and the dissipator are real, F119 §7's reciprocity), so
λ_max(Tr_in J₊) = λ_max(Tr_out J₊) and the J₊ checks cannot tell the two partial traces apart;
the program's point at N = 4 can.
Controls run the same functions where they must fail: at a coupling below or
off the threshold, with one sector left out of P, on a single configuration. The last section compares the
numbers of D06_SPECTRAL_GAP's section "The time read against runs" with this
run, as integers after the stated rounding or as lists of couplings, against
literals written here: an edit of the page does not reach them, and the lists
at 1/100 are this script's own earlier output, pinned so that a change is
seen. The doses and the hand formula's value are arithmetic on closed forms.
The closed forms meet the propagation in the two float-against-exact checks,
the coin formula at t_D6 for N = 2..5 and the hand formula at three times at
N = 2; the doses themselves, and the normal approximation, are reached by no
run.

Run:  python simulations/d6_time_reading.py   (needs cvxpy with the Clarabel solver, for the program)
Writes simulations/results/d6_time_reading.txt
"""
import sys
from fractions import Fraction
from math import ceil, comb, floor, gcd, log, sqrt, exp
from pathlib import Path
from statistics import NormalDist

import numpy as np
from scipy.linalg import expm

EPS = np.finfo(float).eps
GAMMA = 1.0
THRESHOLD = {
    "Heisenberg": {2: 0.500000, 3: 0.800243, 4: 1.342243, 5: 1.819350},
    "XY": {2: 0.500000, 3: 0.707107, 4: 0.939271, 5: 1.186087},
}
RATIOS = [1.0001, 1.001, 1.01, 1.02, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75,
          2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 40.0]
FLOAT_MODEL_C = 64.0      # float-vs-exact gate: |difference| <= C·eps·t·‖L‖₂, a tolerance; the measured ratios are printed
RATE_C = 1e4              # a rate counts as 2γ, or as a kernel rate, within RATE_C·eps·‖L‖₂, and as below 2γ beyond it
SHIFT_C = 64.0            # a dual point is shifted by SHIFT_C·eps·‖Z‖₂ past its smallest eigenvalue, the eigensolver's margin

# What docs/proofs/derivations/D06_SPECTRAL_GAP.md states, compared in stated_numbers().
STATED_TABLE = {("Heisenberg", 2): 3575, ("Heisenberg", 3): 1319, ("Heisenberg", 4): 385, ("Heisenberg", 5): 112,
                ("XY", 2): 3575, ("XY", 3): 1864, ("XY", 4): 816, ("XY", 5): 313}       # ceil(largest bound·1e4)
STATED_N2_ABOVE_QUARTER = [1.0001, 1.001, 1.01, 1.02, 1.05, 1.1]                        # bound > 1/4, both chains
STATED_BLOCK = {("Heisenberg", 2): 1892, ("Heisenberg", 3): 803, ("Heisenberg", 4): 230, ("Heisenberg", 5): 77,
                ("XY", 2): 1892, ("XY", 3): 1073, ("XY", 4): 480, ("XY", 5): 183}       # ceil(largest block bound·1e4)
STATED_SEARCH = 179                                                                     # ceil(largest search value at N = 2 ·1e3)
STATED_HAND = 1463                                                                      # round(T(|01⟩, t_D6)·1e4) at Q = 1/2
STATED_VIOLATED = {("Heisenberg", 2): "all", ("Heisenberg", 3): "all", ("Heisenberg", 4): [], ("Heisenberg", 5): [],
                   ("XY", 2): "all", ("XY", 3): "all", ("XY", 4): [1.0001, 1.001, 1.01, 1.02], ("XY", 5): []}
STATED_BELOW_HUNDREDTH = {("Heisenberg", 2): [], ("Heisenberg", 3): [], ("XY", 2): [], ("XY", 3): [],
                    ("Heisenberg", 4): [r for r in RATIOS if r >= 1.02], ("Heisenberg", 5): list(RATIOS),
                    ("XY", 4): [r for r in RATIOS if r >= 1.1], ("XY", 5): list(RATIOS)}   # the smallest of the three bounds ≤ 1/100
STATED_FOUND_ABOVE = {("Heisenberg", 2): "all", ("Heisenberg", 3): "all", ("Heisenberg", 4): [1.0001, 1.001, 1.01],
                      ("Heisenberg", 5): [], ("XY", 2): "all", ("XY", 3): "all",
                      ("XY", 4): [1.0001, 1.001, 1.01, 1.02, 1.05], ("XY", 5): []}       # the search finds a start above 1/100
STATED_SEARCH_H4, STATED_SEARCH_XY4 = 116, 143                                         # floor of ·1e4: Heisenberg N = 4 at 1.0001, XY N = 4 at 1.05
STATED_THIRD = {("Heisenberg", 2): 1806, ("Heisenberg", 3): 506, ("Heisenberg", 4): 125, ("Heisenberg", 5): 31,
                ("XY", 2): 1806, ("XY", 3): 708, ("XY", 4): 260, ("XY", 5): 80}                                                                       # ceil(largest third bound at Z = J₊ ·1e4)
STATED_PROGRAM_AT = [("Heisenberg", 4, 1.02)]                                           # where Z = J₊ leaves 1/100 undecided
STATED_PROGRAM, STATED_SEARCH_PROGRAM = 975, 9746                                       # there: ceil(·1e5) of the program's point, floor(·1e6) of the search
STATED_ANCHOR, STATED_ANCHOR_FREE = 17871, 18052                                        # ceil(·1e5) at N = 2, 1.0001: program and search; Z = J₊
STATED_1100 = 193                                                                       # floor(T(|1100⟩)·1e4), XY N = 4, ratio 1.0001
STATED_DOSE = {2: 441, 3: 529, 4: 603, 5: 634, 1000: 1952}                              # round(K(1/4)·1e3)
STATED_DOSE_BAND = (0.22, 0.27)                                                         # K − ln(N)/4 at the seven N
STATED_DOSE_LIMIT, STATED_DOSE_1000 = 2253, 2252                                        # round(·1e4): normal approximation, N = 1000
STATED_AT_THRESHOLD = {("Heisenberg", 2): 35750, ("XY", 2): 35750, ("XY", 3): 18642}    # round(bound·1e5) at the defective threshold
STATED_FLOOR_RATIO_MAX, STATED_FLOOR_RATIO_ONE = 114, 65                                # ceil(max ‖E‖·4^N·10); points reading 1.0000
STATED_NEAREST = 988                                                                    # round(·1e5): the compared value nearest its ε, against 1/100

OUT = []
CHECKS = []


def say(line=""):
    OUT.append(line)


def progress(text):
    print(text, file=sys.stderr, flush=True)


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))


# ---------------------------------------------------------------- exact (integers, Fractions)

def h_int(N, family):
    """H/J as an integer matrix: XX + YY = 2·(|01⟩⟨10| + |10⟩⟨01|) on a bond, ZZ = ±1."""
    d = 2 ** N
    H = np.zeros((d, d), dtype=np.int64)
    for l in range(N - 1):
        a, b = 1 << (N - 1 - l), 1 << (N - 2 - l)
        for i in range(d):
            ba, bb = bool(i & a), bool(i & b)
            if ba != bb:
                H[i ^ a ^ b, i] += 2
            if family == "Heisenberg":
                H[i, i] += 1 if ba == bb else -1
    return H


def popcounts(N):
    return np.array([bin(i).count("1") for i in range(2 ** N)])


def product_int(N, a, b):
    """⊗(a·I + b·X) as an integer matrix."""
    one = np.array([[a, b], [b, a]], dtype=np.int64)
    out = np.array([[1]], dtype=np.int64)
    for _ in range(N):
        out = np.kron(out, one)
    return out


def coin_tv(N, g):
    """Total variation between N coins of bias g and N fair coins; exact for a Fraction g."""
    half = Fraction(1, 2) if isinstance(g, Fraction) else 0.5
    tv = 0
    for k in range(N + 1):
        p = comb(N, k) * ((1 + g) * half) ** k * ((1 - g) * half) ** (N - k)
        q = comb(N, k) * half ** N
        tv += abs(p - q)
    return tv * half


def sector_vectors(N):
    """vec(P_w) for w = 0..N as integer vectors."""
    pc = popcounts(N)
    return [np.diag((pc == w).astype(np.int64)).reshape(-1) for w in range(N + 1)]


def projector_int(N, drop=None):
    """(M, lcm) with M/lcm the Hilbert-Schmidt-orthogonal projector onto span{P_w}; `drop` leaves one sector out."""
    lcm_ = 1
    for w in range(N + 1):
        lcm_ = lcm_ * comb(N, w) // gcd(lcm_, comb(N, w))
    M = np.zeros((4 ** N, 4 ** N), dtype=np.int64)
    for w, d in enumerate(sector_vectors(N)):
        if w != drop:
            M += (lcm_ // comb(N, w)) * np.outer(d, d)
    return M, lcm_


def exact_part():
    say("=" * 78)
    say("EXACT PART (integers and Fractions)")
    say("=" * 78)
    say()
    say("The time: e^(−gap·t_D6) = 4^(−N) with gap = 2γ, t_D6 = N·ln(4)/(2γ).")
    for N in (2, 3, 4, 5):
        say(f"  N={N}: t_D6·γ = N·ln(4)/2 = {N * log(4) / 2:.6f},  4^(−N) = 1/{4 ** N}")
    say()

    # the sector projectors lie in the kernel: [H, P_w] = 0 exactly, and a diagonal operator is untouched by Z light
    ok, control = True, True
    for family in ("Heisenberg", "XY"):
        for N in (2, 3, 4, 5):
            H, pc = h_int(N, family), popcounts(N)
            for w in range(N + 1):
                P = np.diag((pc == w).astype(np.int64))
                ok &= not np.any(H @ P - P @ H)
            one = np.zeros_like(H); one[1, 1] = 1          # a single configuration of popcount 1: not in the kernel
            control &= bool(np.any(H @ one - one @ H))
    check("[H, P_w] = 0 exactly for every sector projector, both chains, N = 2..5", ok)
    check("control: a single configuration's projector does not commute with H (both chains, N = 2..5)", control)

    # the projector onto span{P_w} in integers: M = Σ_w (lcm/C(N,w))·d_w d_wᵀ, P = M/lcm
    ok = True
    for N in (2, 3, 4, 5):
        M, lcm_ = projector_int(N)
        ok &= bool(np.array_equal(M @ M, lcm_ * M))
        ok &= all(np.array_equal(M @ d, lcm_ * d) for d in sector_vectors(N))
        ok &= not np.array_equal(projector_int(N, drop=1)[0] @ sector_vectors(N)[1], lcm_ * sector_vectors(N)[1])
    check("P = M/lcm with M·M = lcm·M and M·vec(P_w) = lcm·vec(P_w) in integers (N = 2..5); not with a sector left out", ok)

    # |+>^N: the product ⊗(a·I + b·X) commutes with the Heisenberg H for integer a, b; not with the XY H
    ok, control = True, True
    for N in (2, 3, 4, 5):
        for a, b in ((1, 1), (64, 1), (7, 3), (1024, 1), (5, -2)):
            R = product_int(N, a, b)
            Hh, Hx = h_int(N, "Heisenberg"), h_int(N, "XY")
            ok &= not np.any(Hh @ R - R @ Hh)
            control &= bool(np.any(Hx @ R - R @ Hx))
    check("[H, ⊗(a·I + b·X)] = 0 exactly on the Heisenberg chain (five integer pairs, N = 2..5)", ok)
    check("control: the same product does not commute with the XY chain's H", control)

    say()
    say("|+⟩^N on the Heisenberg chain at t_D6, where g = 4^(−N): trace distance to I/2^N, exact")
    exact_tv = {}
    for N in (2, 3, 4, 5):
        tv = coin_tv(N, Fraction(1, 4 ** N))
        exact_tv[N] = tv
        rel = ">" if tv > Fraction(1, 100) else "<"
        say(f"  N={N}: T = {tv.numerator}/{tv.denominator} = {float(tv):.6e}   {rel} 1/100,   T·4^N = {float(tv * 4 ** N):.6f}")
    check("T(|+⟩^N, t_D6) is 33/1024 at N = 2 and 12287/1048576 at N = 3 (exact)",
          exact_tv[2] == Fraction(33, 1024) and exact_tv[3] == Fraction(12287, 1048576))
    check("T(|+⟩^N, t_D6) < 1/100 at N = 4 and N = 5 (exact)",
          exact_tv[4] < Fraction(1, 100) and exact_tv[5] < Fraction(1, 100))

    say()
    say("|+⟩^N on the Heisenberg chain: dose K = γt at which T falls to 1/4 (a float bisection on the coin formula)")
    say("     N      K(1/4)    ln(N)/4    K − ln(N)/4     N·ln(4)/2")
    dose = {}
    for N in (2, 3, 4, 5, 10, 100, 1000):
        lo, hi = 0.0, 50.0
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if coin_tv(N, exp(-2 * mid)) > 0.25 else (lo, mid)
        dose[N] = hi
        say(f"  {N:5d}   {hi:9.6f}  {log(N) / 4:9.6f}   {hi - log(N) / 4:9.6f}   {N * log(4) / 2:11.4f}")
    say()
    return exact_tv, dose


# ---------------------------------------------------------------- float (propagation)

def liouvillian(N, Q, family):
    d = 2 ** N
    H = Q * GAMMA * h_int(N, family).astype(complex)
    Id = np.eye(d)
    L = -1j * (np.kron(H, Id) - np.kron(Id, H.T))
    idx = np.arange(d)
    k = np.array([[bin(i ^ j).count("1") for j in idx] for i in idx]).reshape(-1)
    L[np.arange(d * d), np.arange(d * d)] += -2.0 * GAMMA * k
    return L


def kernel_projector(N, drop=None):
    """Orthogonal projector (Hilbert-Schmidt) onto span{P_w}; `drop` leaves one sector out (the control)."""
    M, lcm_ = projector_int(N, drop)
    return M / lcm_


def trace_distance(A):
    return 0.5 * np.abs(np.linalg.eigvalsh((A + A.conj().T) / 2)).sum()


def ket(N, bits):
    v = np.zeros(2 ** N, complex)
    v[int(bits, 2)] = 1.0
    return v


def named_starts(N):
    d = 2 ** N
    rng = np.random.default_rng(20261205)
    vac = ket(N, "0" * N)
    first = ket(N, "1" + "0" * (N - 1))
    W = sum(ket(N, "0" * l + "1" + "0" * (N - 1 - l)) for l in range(N)) / sqrt(N)
    out = {
        "plus^N": np.ones(d, complex) / sqrt(d),
        "Neel": ket(N, "".join("01"[i % 2] for i in range(N))),
        "left half": ket(N, "1" * (N // 2) + "0" * (N - N // 2)),
        "first site": first,
        "vac+W": (vac + W) / sqrt(2),
        "vac+first": (vac + first) / sqrt(2),
        "GHZ": (vac + ket(N, "1" * N)) / sqrt(2),
    }
    for i in range(3):
        r = rng.normal(size=d) + 1j * rng.normal(size=d)
        out[f"rand{i}"] = r / np.linalg.norm(r)
    return out


def bound_every_start(E, N):
    return 0.5 * sqrt(2 ** N) * np.linalg.norm(E, 2)


def worst_named(E, N):
    d, best, who = 2 ** N, 0.0, ""
    for name, v in named_starts(N).items():
        T = trace_distance((E @ np.outer(v, v.conj()).reshape(-1)).reshape(d, d))
        if T > best:
            best, who = T, name
    return best, who


def search_pure_starts(E, N, restarts=10, sweeps=200):
    """Largest T found over pure starts by alternating maximisation (module docstring). A search, not a bound.

    Starts from the ten starts and `restarts` random ones; a start's climb ends when T stops rising or after `sweeps`."""
    d = 2 ** N
    Eh = E.conj().T
    rng = np.random.default_rng(11)
    starts = list(named_starts(N).values())
    for _ in range(restarts):
        r = rng.normal(size=d) + 1j * rng.normal(size=d)
        starts.append(r / np.linalg.norm(r))
    best = 0.0
    for v in starts:
        T_prev = -1.0
        for _ in range(sweeps):
            A = (E @ np.outer(v, v.conj()).reshape(-1)).reshape(d, d)
            T = trace_distance(A)              # the same function as worst_named, so a start's first value is that one exactly
            if T <= T_prev:
                break
            T_prev = T
            w, V = np.linalg.eigh((A + A.conj().T) / 2)
            U = (V * np.sign(w)) @ V.conj().T
            G = (Eh @ U.reshape(-1)).reshape(d, d)
            v = np.linalg.eigh((G + G.conj().T) / 2)[1][:, -1]
        best = max(best, T_prev)
    return best


def block_bound(L, N, t):
    """λ_max(K) of the module docstring, from the blocks of L over (popcount of ket, popcount of bra).

    Returns (bound, largest entry of L between two blocks). An entry of L between two blocks is a product
    with an exact zero of H, so that last number is exactly 0.0."""
    d, pc = 2 ** N, popcounts(N)
    ket, bra = np.repeat(pc, d), np.tile(pc, d)
    P = kernel_projector(N)
    same = (ket[:, None] == ket[None, :]) & (bra[:, None] == bra[None, :])
    off = np.abs(L[~same]).max()
    norms = {}
    for a in range(N + 1):
        for b in range(N + 1):
            idx = np.where((ket == a) & (bra == b))[0]
            norms[(a, b)] = np.linalg.norm(expm(L[np.ix_(idx, idx)] * t) - P[np.ix_(idx, idx)], 2)
    K = np.zeros((N + 1, N + 1))
    for a in range(N + 1):
        K[a, a] = 0.5 * norms[(a, a)] * sqrt(comb(N, a) - 1)
        for b in range(a + 1, N + 1):
            K[a, b] = K[b, a] = 0.5 * sqrt(min(comb(N, a), comb(N, b))) * max(norms[(a, b)], norms[(b, a)])
    return np.linalg.eigvalsh(K)[-1], off


def choi_raw(E, N):
    d = 2 ** N
    return E.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)


def choi(E, N):
    """J = Σ_ij E(|i⟩⟨j|) ⊗ |i⟩⟨j|, output factor first, its Hermitian part (E keeps Hermiticity; the scan prints
    the largest |J − J†| it drops).

    E acts on ρ.reshape(-1), so column i·d + j of E is vec E(|i⟩⟨j|) and J[(a, i), (b, j)] = E(|i⟩⟨j|)[a, b]."""
    J = choi_raw(E, N)
    return (J + J.conj().T) / 2


def tr_out(M, N):
    d = 2 ** N
    return np.einsum("aiaj->ij", M.reshape(d, d, d, d))


def dual_point_bound(J, Z, N):
    """λ_max(Tr_out Z) after shifting Z by a multiple of the identity until Z − J ⪰ 0 and Z ⪰ 0 (module docstring).

    Returns (bound, total shift, smallest eigenvalue of Z − J and of Z recomputed after the shift)."""
    I = np.eye(len(J))
    total = 0.0
    for part in (lambda Z: Z - J, lambda Z: Z):
        low = np.linalg.eigvalsh(part(Z))[0]
        if low < 0:
            s = -low + SHIFT_C * EPS * np.linalg.norm(Z, 2)
            Z, total = Z + s * I, total + s
    return np.linalg.eigvalsh(tr_out(Z, N))[-1], total, np.linalg.eigvalsh(Z - J)[0], np.linalg.eigvalsh(Z)[0]


def third_bound_free(E, N):
    """The third bound at Z = J₊, the positive part of the Choi matrix: (bound, shift, smallest eigenvalues after it)."""
    J = choi(E, N)
    w, U = np.linalg.eigh(J)
    return dual_point_bound(J, (U * np.clip(w, 0, None)) @ U.conj().T, N)


def third_bound_program(E, N):
    """The third bound at the dual point of Watrous' program, solved on the pairs of equal popcount and read on the
    full space (module docstring). Returns (bound, shift, smallest eigenvalues after it, largest |J| off those pairs)."""
    import cvxpy as cp
    d, pc = 2 ** N, popcounts(N)
    J = choi(E, N)
    pairs = np.array([a * d + i for a in range(d) for i in range(d) if pc[a] == pc[i]])
    off = np.ones(d * d, bool)
    off[pairs] = False
    outside = max(np.abs(J[off]).max(), np.abs(J[:, off]).max())
    m = len(pairs)
    Z = cp.Variable((m, m), hermitian=True)
    s = cp.Variable()
    traced = 0
    for a in range(d):
        ks = [k for k, p in enumerate(pairs) if p // d == a]
        S = np.zeros((d, m))
        S[[pairs[k] % d for k in ks], ks] = 1.0
        traced = traced + S @ Z @ S.T
    cp.Problem(cp.Minimize(s), [Z >> 0, Z - J[np.ix_(pairs, pairs)] >> 0, s * np.eye(d) - traced >> 0]).solve(solver=cp.CLARABEL)
    full = np.zeros((d * d, d * d), complex)
    full[np.ix_(pairs, pairs)] = (Z.value + Z.value.conj().T) / 2
    return dual_point_bound(J, full, N) + (outside,)


def slowest_rate(L):
    """(smallest decay rate that is not a kernel rate, number of kernel rates, ‖L‖₂, largest |kernel rate|).

    A kernel rate is one within RATE_C·eps·‖L‖₂ of zero."""
    rates = -np.linalg.eigvals(L).real
    normL = np.linalg.norm(L, 2)
    kernel = np.abs(rates) <= RATE_C * EPS * normL
    return np.min(rates[~kernel]), int(kernel.sum()), normL, np.abs(rates[kernel]).max()


def n2_run_and_hand(Q, t):
    """N = 2 from |01⟩ at coupling Q: (T of the propagated run, the hand formula of the threshold Q = 1/2, the tolerance)."""
    L = liouvillian(2, Q, "Heisenberg")
    x = 2 * GAMMA * t
    hand = 0.5 * sqrt((1 + x) ** 2 + x ** 2) * exp(-x)
    v = ket(2, "01")
    rho0 = np.outer(v, v.conj())
    rho_inf = (kernel_projector(2) @ rho0.reshape(-1)).reshape(4, 4)
    T = trace_distance((expm(L * t) @ rho0.reshape(-1)).reshape(4, 4) - rho_inf)
    return T, hand, FLOAT_MODEL_C * EPS * t * np.linalg.norm(L, 2)


def norm_and_block_at(family, N, Q):
    """At t_D6 and coupling Q: (E, ‖E‖, σ·e^(−x) of the 2×2 block with x = 2γ·t_D6, e^(−x), the tolerance)."""
    t = N * log(4) / (2 * GAMMA)
    x = 2 * GAMMA * t
    L = liouvillian(N, Q, family)
    E = expm(L * t) - kernel_projector(N)
    return E, np.linalg.norm(E, 2), (x + sqrt(1 + x * x)) * exp(-x), exp(-x), FLOAT_MODEL_C * EPS * t * np.linalg.norm(L, 2)


def float_part(exact_tv):
    say("=" * 78)
    say("FLOAT PART (dense propagation, γ = 1)")
    say("=" * 78)
    say()

    # ---- float against exact: |+>^N on the Heisenberg chain, and the N = 2 threshold by hand
    say("Float against exact, tolerance C·eps·t·‖L‖₂ (ratio printed, gate at C = %g)" % FLOAT_MODEL_C)
    worst_ratio = 0.0
    for N in (2, 3, 4, 5):
        t = N * log(4) / (2 * GAMMA)
        for Q in (1.0, 5.0, 20.0, 80.0):
            L = liouvillian(N, Q, "Heisenberg")
            scale = EPS * t * np.linalg.norm(L, 2)
            d = 2 ** N
            v = np.ones(d) / sqrt(d)
            rho_t = (expm(L * t) @ np.outer(v, v).reshape(-1)).reshape(d, d)
            T = trace_distance(rho_t - np.eye(d) / d)
            ratio = abs(T - float(exact_tv[N])) / scale
            worst_ratio = max(worst_ratio, ratio)
            say(f"  |+⟩^{N}, Q={Q:5.1f}: T = {T:.12e}, exact {float(exact_tv[N]):.12e}, |difference|/(eps·t·‖L‖₂) = {ratio:.3f}")
    check("propagated |+⟩^N meets the exact coin value within the tolerance (N = 2..5, four Q)",
          worst_ratio <= FLOAT_MODEL_C, f"largest ratio {worst_ratio:.3f}")

    say()
    say("N = 2 at the threshold Q = 1/2, the Néel start |01⟩, by hand: (z, y) = (1 + 2γt, −2γt)·e^(−2γt), T = ½·√(z² + y²)")
    worst_ratio, hand_at_td6 = 0.0, None
    for t in (0.3, 2 * log(4) / 2, 3.0):
        T, hand, tol = n2_run_and_hand(0.5, t)
        if t == 2 * log(4) / 2:
            hand_at_td6 = hand
        ratio = abs(T - hand) / (tol / FLOAT_MODEL_C)
        worst_ratio = max(worst_ratio, ratio)
        say(f"  t = {t:.6f}: T = {T:.12f}, by hand {hand:.12f}, |difference|/(eps·t·‖L‖₂) = {ratio:.3f}")
    check("the N = 2 run at the threshold meets the hand formula within the tolerance",
          worst_ratio <= FLOAT_MODEL_C, f"largest ratio {worst_ratio:.3f}")
    T075, hand, tol = n2_run_and_hand(0.75, 2 * log(4) / 2)
    check("control: at Q = 0.75 the same run misses the threshold's hand formula",
          abs(T075 - hand) > tol, f"T = {T075:.6f} against {hand:.6f}, {abs(T075 - hand) / tol:.1e} tolerances")

    # ---- the bound across the scan
    say()
    say("The first bound at t_D6 for every start, ½·2^(N/2)·‖e^(tL) − P‖, the block bound λ_max(K), the third bound at Z = J₊,")
    say("the largest T among ten starts")
    say("(seven named, three random pure states; at N = 2 and N = 3 the left-half and the first-site start coincide)")
    say("and the largest T a search over pure starts finds (alternating maximisation from the ten and ten random ones),")
    say("at Q = ratio × threshold.")
    say("Columns: ratio, ‖e^(tL) − P‖·4^N, first bound, block bound, third bound (Z = J₊), largest T among the ten (start),")
    say("largest T of the search,")
    say("smallest decay rate that is no kernel rate over 2γ minus 1, and the largest entry of L·vec(P_w) over w.")
    say("A rate within %g·eps·‖L‖₂ of zero counts as a kernel rate." % RATE_C)
    table, herm_defect = {}, 0.0
    for family in ("Heisenberg", "XY"):
        for N in (2, 3, 4, 5):
            say()
            say(f"  {family}, N = {N}, threshold {THRESHOLD[family][N]:.6f}, t_D6·γ = {N * log(4) / 2:.6f}")
            progress(f"scan {family} N={N}")
            P = kernel_projector(N)
            t = N * log(4) / (2 * GAMMA)
            for r in RATIOS:
                Q = r * THRESHOLD[family][N]
                L = liouvillian(N, Q, family)
                E = expm(L * t) - P
                bnd = bound_every_start(E, N)
                worst, who = worst_named(E, N)
                found = search_pure_starts(E, N)
                gap, zeros, normL, kmax = slowest_rate(L)
                kres = max(np.abs(L @ d).max() for d in sector_vectors(N))
                blk, off = block_bound(L, N, t)
                third = third_bound_free(E, N)
                Jraw = choi_raw(E, N)
                herm_defect = max(herm_defect, np.abs(Jraw - Jraw.conj().T).max())
                table[(family, N, r)] = (bnd, worst, who, gap, normL, kres, np.linalg.norm(E, 2), zeros, kmax, found, blk, off, third)
                say(f"    {r:8.4f}  {np.linalg.norm(E, 2) * 4 ** N:9.4f}  {bnd:.4e}  {blk:.4e}  {third[0]:.4e}  {worst:.4e} ({who:10s})  {found:.4e}  {gap / (2 * GAMMA) - 1:+.1e}  {kres:.1e}")
    say()

    # the scan sits in the 2γ regime, and the thresholds are bracketed: 2γ just above, below 2γ just below
    per_n = {N: max(abs(v[3] - 2 * GAMMA) / (EPS * v[4]) for k, v in table.items() if k[1] == N) for N in (2, 3, 4, 5)}
    check("every scan point has smallest nonzero decay rate 2γ (|rate − 2γ| ≤ %g·eps·‖L‖₂)" % RATE_C,
          max(per_n.values()) <= RATE_C,
          "largest |rate − 2γ|/(eps·‖L‖₂) at N = 2..5: " + ", ".join(f"{per_n[N]:.1f}" for N in (2, 3, 4, 5)))
    say("  At 0.9999 times each threshold: 1 − (smallest nonzero rate)/2γ, and (2γ − rate)/(eps·‖L‖₂)")
    below = []
    for family in ("Heisenberg", "XY"):
        for N in (2, 3, 4, 5):
            gap, zeros, normL, kmax = slowest_rate(liouvillian(N, 0.9999 * THRESHOLD[family][N], family))
            below.append((2 * GAMMA - gap) / (EPS * normL))
            say(f"    {family:10s} N={N}: {1 - gap / (2 * GAMMA):.3e}   {below[-1]:.2e}")
    check("at 0.9999 times each threshold the smallest nonzero rate is below 2γ (by more than %g·eps·‖L‖₂)" % RATE_C,
          min(below) > RATE_C, f"smallest (2γ − rate)/(eps·‖L‖₂) = {min(below):.2e}")
    check("exactly N + 1 rates count as kernel rates at every scan point",
          all(v[7] == k[1] + 1 for k, v in table.items()),
          f"largest kernel rate {max(v[8] / v[4] for v in table.values()):.1e}·‖L‖₂, "
          f"smallest other rate {min(v[3] / v[4] for v in table.values()):.1e}·‖L‖₂")
    least_ok = all(v[6] >= 4.0 ** -k[1] - FLOAT_MODEL_C * EPS * (k[1] * log(4) / (2 * GAMMA)) * v[4] for k, v in table.items())
    check("‖e^(tL) − P‖ is not below e^(−2γ·t_D6) = 4^(−N) at any scan point (within the tolerance C·eps·t·‖L‖₂)",
          least_ok, f"smallest ‖e^(tL) − P‖·4^N − 1 = {min(v[6] * 4 ** k[1] for k, v in table.items()) - 1:.1e}")
    check("L·vec(P_w) is exactly 0.0 for every sector at every scan point", all(v[5] == 0.0 for v in table.values()))
    check("L has no entry between two blocks at any scan point (exactly 0.0; the block bound's precondition)",
          all(v[11] == 0.0 for v in table.values()))
    check("the search is never above any of the three bounds, nor below the largest T among the ten starts",
          all(min(v[0], v[10], v[12][0]) >= v[9] >= v[1] for v in table.values()),
          f"smallest third bound − search {min(v[12][0] - v[9] for v in table.values()):.2e}")
    say(f"  The largest |J − J†| over the scan, dropped where J is replaced by its Hermitian part: {herm_defect:.1e}")
    check("the third bound (Z = J₊) is below the first two at every scan point",
          all(v[12][0] < min(v[0], v[10]) for v in table.values()),
          f"largest ratio to the smaller of the two {max(v[12][0] / min(v[0], v[10]) for v in table.values()):.3f}")
    check("Z = J₊ is a dual point at every scan point: after its shift Z − J and Z have no negative eigenvalue (recomputed)",
          all(v[12][2] >= 0 and v[12][3] >= 0 for v in table.values()),
          f"largest shift {max(v[12][1] for v in table.values()):.1e}")

    # ---- the program, where Z = J₊ leaves 1/100 undecided, and at the anchor N = 2, 1.0001
    program = {}
    say()
    say("Watrous' program on the pairs of equal popcount, its point read on the full space (module docstring)")
    open_after_free = sorted(k for k, v in table.items() if min(v[0], v[10], v[12][0]) > 0.01 >= v[9])
    for key in open_after_free + [("Heisenberg", 2, 1.0001)]:
        family, N, r = key
        progress(f"program {family} N={N} ratio {r}")
        E = expm(liouvillian(N, r * THRESHOLD[family][N], family) * (N * log(4) / (2 * GAMMA))) - kernel_projector(N)
        program[key] = third_bound_program(E, N)
        bound, shift, low1, low2, outside = program[key]
        say(f"    {family:10s} N={N} ratio {r:g}: bound {bound:.9f} (Z = J₊: {table[key][12][0]:.9f}), search {table[key][9]:.9f}, "
            f"shift {shift:.1e}, smallest eigenvalues after it {low1:.1e} {low2:.1e}, largest |J| off the pairs {outside:.1e}")
    check("J is exactly 0.0 off the pairs of equal popcount where the program runs (the reduction's precondition)",
          all(v[4] == 0.0 for v in program.values()))
    check("the program's points, after their shift, have Z − J and Z without a negative eigenvalue (recomputed)",
          all(v[2] >= 0 and v[3] >= 0 for v in program.values()), f"largest shift {max(v[1] for v in program.values()):.1e}")
    check("the program's points are never below the search nor above Z = J₊",
          all(table[k][9] <= v[0] <= table[k][12][0] for k, v in program.items()))

    def smallest(key):
        v = table[key]
        return min(v[0], v[10], v[12][0], program[key][0] if key in program else np.inf)

    # readings at 1/4 and 1/100

    def by_group(keys):
        return "; ".join(f"{f} N={N}: ratios " + ",".join(f"{r:g}" for (ff, NN, r) in keys if (ff, NN) == (f, N))
                         for f, N in sorted({(k[0], k[1]) for k in keys})) or "none"
    say("  The block bound is the larger of the first two at: " + by_group(sorted(k for k, v in table.items() if v[10] > v[0])))
    say("  Scan points where the first bound exceeds 1/4: " + by_group(sorted(k for k, v in table.items() if v[0] > 0.25)))
    say("  Scan points where the block bound exceeds 1/4: " + by_group(sorted(k for k, v in table.items() if v[10] > 0.25)))
    say("  One of the ten starts exceeds 1/100 at: " + by_group(sorted(k for k, v in table.items() if v[1] > 0.01)))
    say("  The search finds a start above 1/100 at: " + by_group(sorted(k for k, v in table.items() if v[9] > 0.01)))
    say("  The smaller of the first two bounds is at most 1/100 at: " + by_group(sorted(k for k, v in table.items() if min(v[0], v[10]) <= 0.01)))
    say("  Z = J₊ alone leaves 1/100 undecided at: " + by_group(open_after_free))
    say("  The smallest of the three bounds is at most 1/100 at: " + by_group(sorted(k for k in table if smallest(k) <= 0.01)))
    say("  Undecided at 1/100 (every bound above it, no start found above it): " +
        by_group(sorted(k for k, v in table.items() if smallest(k) > 0.01 >= v[9])))

    # ---- the defective thresholds: the norm against the defective 2×2 block's
    say()
    say("At the threshold itself where it is a defective point: ‖e^(tL) − P‖ against (x + √(1 + x²))·e^(−x), x = N·ln 4")
    at_threshold, worst_ratio, worst_block, worst_first = {}, 0.0, 0.0, 0.0
    for family, N, Q in [("Heisenberg", 2, 0.5), ("XY", 2, 0.5), ("XY", 3, sqrt(0.5))]:
        E, norm, form, decay, tol = norm_and_block_at(family, N, Q)
        ratio = abs(norm - form) / (tol / FLOAT_MODEL_C)
        worst_ratio = max(worst_ratio, ratio)
        at_threshold[(family, N)] = bound_every_start(E, N)
        worst_first = max(worst_first, abs(at_threshold[(family, N)] - 0.5 * sqrt(2 ** N) * form) / (0.5 * sqrt(2 ** N) * tol / FLOAT_MODEL_C))
        say(f"    {family:10s} N={N}, Q = {Q:.9f}: norm {norm:.12f}, block {form:.12f}, "
            f"|difference|/(eps·t·‖L‖₂) = {ratio:.3f}, bound {at_threshold[(family, N)]:.6f}")
        if N == 2:
            K = np.array([[0.0, 0.5 * decay, 0.5 * decay ** 2], [0.5 * decay, 0.5 * form, 0.5 * decay], [0.5 * decay ** 2, 0.5 * decay, 0.0]])
            closed = np.linalg.eigvalsh(K)[-1]
            got = block_bound(liouvillian(2, Q, family), 2, N * log(4) / (2 * GAMMA))[0]
            worst_block = max(worst_block, abs(got - closed) / (tol / FLOAT_MODEL_C))
            say(f"    {family:10s} N=2: block bound {got:.12f}, closed form {closed:.12f}")
    check("at the defective thresholds the norm is that of the 2×2 block of the hand formula, within the tolerance C·eps·t·‖L‖₂",
          worst_ratio <= FLOAT_MODEL_C, f"largest ratio {worst_ratio:.3f}")
    check("there bound_every_start returns ½·2^(N/2)·σ·e^(−x), within the tolerance",
          worst_first <= FLOAT_MODEL_C, f"largest ratio {worst_first:.3f}")
    check("there the N = 2 block bound is λ_max of the K written from σ·e^(−x), e^(−x), e^(−2x), within the tolerance",
          worst_block <= FLOAT_MODEL_C, f"largest ratio {worst_block:.3f}")
    E, norm, form, decay, tol = norm_and_block_at("Heisenberg", 3, sqrt((1 + sqrt(17)) / 8))
    check("control: at the Heisenberg chain's threshold at N = 3, no defective point, the norm misses that block's",
          abs(norm - form) > tol, f"by {abs(norm - form):.4f}, {abs(norm - form) / tol:.1e} tolerances")

    # ---- controls through the same functions
    say()
    say("Controls")
    ok_below, ok_norm, ok_partner = True, True, True
    for family in ("Heisenberg", "XY"):
        for N in (2, 3, 4, 5):
            t = N * log(4) / (2 * GAMMA)
            P = kernel_projector(N)
            E = expm(liouvillian(N, 0.1, family) * t) - P
            bnd = bound_every_start(E, N)
            worst, who = worst_named(E, N)
            blk = block_bound(liouvillian(N, 0.1, family), N, t)[0]
            ok_below &= bnd > 0.25 and blk > 0.25 and worst > 0.25
            say(f"    {family:10s} N={N}, Q = 0.1 (below the threshold): first bound {bnd:.4f}, block bound {blk:.4f}, largest named T {worst:.4f} ({who})")
            Q = 3.0 * THRESHOLD[family][N]
            L = liouvillian(N, Q, family)
            E = expm(L * t) - kernel_projector(N, drop=1)
            ok_norm &= np.linalg.norm(E, 2) >= 1 - FLOAT_MODEL_C * EPS * t * np.linalg.norm(L, 2)
            single = np.zeros(4 ** N); single[2 ** N + 1] = 1.0          # vec of |0..01⟩⟨0..01|, not in the kernel
            ok_partner &= np.abs(L @ single).max() > 0.0
    check("control: at Q = 0.1 both bounds and a named start exceed 1/4 (N = 2..5, both chains)", ok_below)
    check("control: with the sector w = 1 left out of P the norm ‖e^(tL) − P‖ is not below 1", ok_norm)
    check("control: L applied to a single configuration's projector is not 0.0 (the partner of L·vec(P_w))", ok_partner)
    say()
    return table, hand_at_td6, at_threshold, program


def stated_numbers(table, hand_at_td6, at_threshold, program, dose):
    """The numbers of D06_SPECTRAL_GAP's section on the time, against this run, as integers after the stated rounding."""
    say("=" * 78)
    say("THE NUMBERS D06 STATES IN \"THE TIME READ AGAINST RUNS\"")
    say("=" * 78)
    groups = sorted({(f, N) for f, N, _ in table})
    largest = {g: max((table[(g[0], g[1], r)][0], r) for r in RATIOS) for g in groups}
    check("the table: largest first bound per chain and N, rounded up at four decimals",
          all(ceil(largest[g][0] * 1e4) == STATED_TABLE[g] for g in groups),
          ", ".join(f"{largest[g][0]:.6f}" for g in groups))
    largest_blk = {g: max((table[(g[0], g[1], r)][10], r) for r in RATIOS) for g in groups}
    check("the table: largest block bound per chain and N, rounded up at four decimals",
          all(ceil(largest_blk[g][0] * 1e4) == STATED_BLOCK[g] for g in groups),
          ", ".join(f"{largest_blk[g][0]:.6f}" for g in groups))
    largest_third = {g: max((table[(g[0], g[1], r)][12][0], r) for r in RATIOS) for g in groups}
    check("the table: largest third bound (Z = J₊) per chain and N, rounded up at four decimals",
          all(ceil(largest_third[g][0] * 1e4) == STATED_THIRD[g] for g in groups),
          ", ".join(f"{largest_third[g][0]:.6f}" for g in groups))
    check("each of those largest values sits at the coupling nearest the threshold",
          all(largest[g][1] == RATIOS[0] and largest_blk[g][1] == RATIOS[0] and largest_third[g][1] == RATIOS[0] for g in groups))
    check("at the defective thresholds the first bound rounds to 0.35750 (N = 2, both chains) and 0.18642 (XY, N = 3)",
          all(round(at_threshold[g] * 1e5) == STATED_AT_THRESHOLD[g] for g in STATED_AT_THRESHOLD),
          ", ".join(f"{at_threshold[g]:.7f}" for g in STATED_AT_THRESHOLD))
    above = {f: [r for r in RATIOS if table[(f, 2, r)][0] > 0.25] for f in ("Heisenberg", "XY")}
    check("N = 2: the first bound exceeds 1/4 at the six couplings up to 1.1 times the threshold and nowhere else",
          all(above[f] == STATED_N2_ABOVE_QUARTER for f in above))
    ratios = [v[6] * 4 ** k[1] for k, v in table.items()]
    check("‖e^(tL) − P‖·4^N is at most 11.4, and 1.0000 at 65 of the 160 scan points",
          ceil(max(ratios) * 10) == STATED_FLOOR_RATIO_MAX and sum(round(x, 4) == 1.0 for x in ratios) == STATED_FLOOR_RATIO_ONE,
          f"largest {max(ratios):.4f}, {sum(round(x, 4) == 1.0 for x in ratios)} of {len(ratios)}")
    search_n2 = max(v[9] for k, v in table.items() if k[1] == 2)
    check("N = 2: the largest search value rounds up to 0.179", ceil(search_n2 * 1e3) == STATED_SEARCH, f"{search_n2:.6f}")
    check("N = 2 at Q = 1/2 from |01⟩: the hand formula at t_D6 rounds to 0.1463", round(hand_at_td6 * 1e4) == STATED_HAND,
          f"{hand_at_td6:.6f}")
    violated = {g: [r for r in RATIOS if table[(g[0], g[1], r)][1] > 0.01] for g in groups}
    def smallest(key):
        v = table[key]
        return min(v[0], v[10], v[12][0], program[key][0] if key in program else np.inf)
    below = {g: [r for r in RATIOS if smallest((g[0], g[1], r)) <= 0.01] for g in groups}
    check("1/100: one of the ten starts exceeds it at every coupling for N = 2, 3, at four for XY N = 4, at no other",
          all(violated[g] == (RATIOS if STATED_VIOLATED[g] == "all" else STATED_VIOLATED[g]) for g in groups))
    check("1/100: the smallest of the three bounds is at most 1/100 at N = 4 from 1.02 (Heisenberg) and 1.1 (XY) on, at every coupling of N = 5, at no other",
          all(below[g] == STATED_BELOW_HUNDREDTH[g] for g in groups))
    check("Z = J₊ alone leaves 1/100 undecided at Heisenberg, N = 4, 1.02 times the threshold, and nowhere else",
          sorted(k for k in program if k != ("Heisenberg", 2, 1.0001)) == STATED_PROGRAM_AT)
    key = STATED_PROGRAM_AT[0]
    check("there the program's point gives 0.00975 (rounded up) and the search's start 0.009746 (rounded down)",
          ceil(program[key][0] * 1e5) == STATED_PROGRAM and floor(table[key][9] * 1e6) == STATED_SEARCH_PROGRAM,
          f"{program[key][0]:.9f}, {table[key][9]:.9f}")
    anchor = ("Heisenberg", 2, 1.0001)
    check("N = 2, 1.0001: the program's point and the search's start both round up to 0.17871; Z = J₊ to 0.18052",
          ceil(program[anchor][0] * 1e5) == STATED_ANCHOR and ceil(table[anchor][9] * 1e5) == STATED_ANCHOR
          and ceil(table[anchor][12][0] * 1e5) == STATED_ANCHOR_FREE,
          f"{program[anchor][0]:.9f}, {table[anchor][9]:.9f}, {table[anchor][12][0]:.9f}")
    above = {g: [r for r in RATIOS if table[(g[0], g[1], r)][9] > 0.01] for g in groups}
    check("1/100: the search finds a start above it at every coupling for N = 2, 3, at N = 4 up to 1.01 (Heisenberg) and 1.05 (XY), at no other",
          all(above[g] == (RATIOS if STATED_FOUND_ABOVE[g] == "all" else STATED_FOUND_ABOVE[g]) for g in groups))
    undecided = [k for k, v in table.items() if smallest(k) > 0.01 >= v[9]]
    check("the search finds 0.0116 (Heisenberg, N = 4, 1.0001) and 0.0143 (XY, N = 4, 1.05), rounded down, and no coupling is left undecided at 1/100",
          floor(table[("Heisenberg", 4, 1.0001)][9] * 1e4) == STATED_SEARCH_H4 and floor(table[("XY", 4, 1.05)][9] * 1e4) == STATED_SEARCH_XY4
          and undecided == [] and len(below[("Heisenberg", 5)]) == len(RATIOS),
          f"{table[('Heisenberg', 4, 1.0001)][9]:.6f}, {table[('XY', 4, 1.05)][9]:.6f}, undecided {undecided}")
    compared = []          # (distance from ε over the tolerance, value, ε)
    for (family, N, r), v in table.items():
        tol = FLOAT_MODEL_C * EPS * (N * log(4) / (2 * GAMMA)) * v[4] * 0.5 * sqrt(2 ** N)
        compared += [(abs(v[0] - 0.25) / tol, v[0], 0.25), (abs(v[0] - 0.01) / tol, v[0], 0.01), (abs(v[1] - 0.01) / tol, v[1], 0.01),
                     (abs(v[9] - 0.01) / tol, v[9], 0.01), (abs(v[10] - 0.25) / tol, v[10], 0.25), (abs(v[10] - 0.01) / tol, v[10], 0.01)]
        tol3 = FLOAT_MODEL_C * EPS * (N * log(4) / (2 * GAMMA)) * v[4] * 2 ** N          # Tr_out sums 2^N blocks of J
        compared += [(abs(v[12][0] - 0.25) / tol3, v[12][0], 0.25), (abs(v[12][0] - 0.01) / tol3, v[12][0], 0.01)]
        if (family, N, r) in program:
            compared.append((abs(program[(family, N, r)][0] - 0.01) / tol3, program[(family, N, r)][0], 0.01))
    nearest = min(compared, key=lambda c: abs(c[1] - c[2]))
    check("no compared value lies within the tolerance of the ε it is compared with; the nearest is 0.00988 against 1/100",
          min(c[0] for c in compared) > 1 and nearest[2] == 0.01 and round(nearest[1] * 1e5) == STATED_NEAREST,
          f"smallest distance {min(c[0] for c in compared):.1e} tolerances; nearest {nearest[1]:.7f} against {nearest[2]:g}")
    four = [table[("XY", 4, r)] for r in STATED_VIOLATED[("XY", 4)]]
    check("XY, N = 4: at those four couplings the start is |1100⟩, 0.0193 at the first, rounded down",
          all(v[2] == "left half" for v in four) and floor(four[0][1] * 1e4) == STATED_1100, f"{four[0][1]:.6f}")
    check("the doses K(1/4) of |+⟩^N round to 0.441, 0.529, 0.603, 0.634 (N = 2..5) and 1.952 (N = 1000)",
          all(round(dose[N] * 1e3) == STATED_DOSE[N] for N in STATED_DOSE),
          ", ".join(f"{dose[N]:.6f}" for N in STATED_DOSE))
    excess = [dose[N] - log(N) / 4 for N in sorted(dose)]
    check("K(1/4) − ln(N)/4 lies between 0.22 and 0.27 at the seven N", all(STATED_DOSE_BAND[0] < e < STATED_DOSE_BAND[1] for e in excess),
          f"{min(excess):.4f} to {max(excess):.4f}")
    limit = -0.5 * log(2 * NormalDist().inv_cdf(5 / 8))
    check("the normal approximation's −½·ln(2Φ⁻¹(5/8)) rounds to 0.2253, the difference at N = 1000 to 0.2252",
          round(limit * 1e4) == STATED_DOSE_LIMIT and round((dose[1000] - log(1000) / 4) * 1e4) == STATED_DOSE_1000,
          f"{limit:.6f}, {dose[1000] - log(1000) / 4:.6f}")
    say()


def main():
    say("D6: the time N·ln(4)/(2γ), read against runs")
    say("H = J·Σ(XX + YY + ZZ) or J·Σ(XX + YY), open chain, Z dephasing γ = 1 on every site, Q = J/γ")
    say()
    exact_tv, dose = exact_part()
    table, hand_at_td6, at_threshold, program = float_part(exact_tv)
    stated_numbers(table, hand_at_td6, at_threshold, program, dose)
    say("=" * 78)
    n_ok = sum(ok for _, ok in CHECKS)
    say(f"{n_ok}/{len(CHECKS)} checks passed")
    text = "\n".join(OUT) + "\n"
    path = Path(__file__).resolve().parent / "results" / "d6_time_reading.txt"
    path.write_bytes(text.encode("utf-8"))
    sys.stdout.buffer.write(text.encode("utf-8"))
    return 0 if n_ok == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
