#!/usr/bin/env python3
"""
One lit seat: which modes sit exactly on the centre line, and why
=================================================================
XY chain H = sum_b (J_b/2)(X_b X_(b+1) + Y_b Y_(b+1)), real couplings, Z light
of rate gamma on ONE seat B only. The palindrome F1 pairs every decay rate
alpha with 2*sigma - alpha, sigma = gamma here, so the centre line of the
spectrum is Re(lambda) = -gamma. This script gates WHY some seats carry modes
exactly on that line, in the pinned blocks of F153, the blocks (p,q) of
coherences |x><y| (p excitations in the ket x, q in the bra y) with one side
empty or full: (p,0), (0,q), (p,N), (N,q). On the XX+YY chain with real
couplings and no fields these are free-fermion problems. F153 already pairs the
pinned blocks whose other index is N/2 about their trace constant at any rate
profile (even N only), and that constant is -sigma; PROOF_R90_FROZEN_DIVISOR
section 9.2 reads the block (2,0) as two free fermions at every profile. What is
gated here reaches the centre line also in pinned blocks whose trace constant
lies elsewhere (where the seat is blind), and at odd N.

In the block (p,0) a coherence |x><0| evolves under -i*H - 2*gamma*n_B, and on
the chain Jordan-Wigner makes that the one-body generator h_eff = h - 2i*gamma*P_B
(h the hopping matrix, P_B the projector on B): every block eigenvalue is -i
times a sum of p one-body eigenvalues E_j, so its decay rate is the sum of the
one-body losses Gamma_j = -Im E_j. The (0,q) block is the complex conjugate, and (p,N), (N,q) are the same with
holes (one-body matrix -h - 2i*gamma*P_B, similar to h_eff under S below).

The chain is bipartite: the sublattice sign S = diag((-1)^l) (the K of
PROOF_K_PARTNERSHIP) gives S h S = -h and S P_B S = P_B, so S h_eff S =
-conj(h_eff), and the one-body eigenvalues pair as E <-> -conj(E), partners
with EQUAL loss. The losses sum to Tr(2*gamma*P_B) = 2*gamma. The Krylov space
of e_B under h has dimension m = N - blind(B) (F157's count); the blind modes
vanish at B and carry no loss. S keeps the Krylov space, so the modes in it
that are their own partner (pure loss, E = -i*y) have the parity of m. In the
Lanczos basis h is tridiagonal with zero diagonal: at even m its determinant is
a product of squares and nonzero, so at small gamma no mode is its own partner;
at odd m it has a zero eigenvalue, so one is from gamma = 0+. If m is even and
no Krylov mode is its own partner (no pair has broken at an exceptional point
yet), every Krylov mode has a partner of equal loss; a set holding one mode
from each pair carries exactly half the total loss, gamma = sigma; and every
such set, with any blind modes added, is a block eigenvalue exactly on the
centre line. That gives 4 * 2^(m/2) * 2^blind such modes across the four pinned
families (the blocks where two families meet carry only the rates 0 and
2*gamma, so nothing is counted twice).

GATES (exact arithmetic, sympy over the Gaussian rationals):
  G1  S h_eff S + conj(h_eff) == 0 on the uniform chain N = 3..7 and on random
      rational couplings at N = 4, 5, 6, every seat, gamma in {1/10, 3/10, 7/10}.
  G2  The pure-loss polynomial q(y) = charpoly(i*h + 2*gamma*P_B) (its real
      roots y are the one-body eigenvalues E = -i*y) has real coefficients
      (the symmetry's consequence), and the number of its roots with y > 0
      (Krylov modes that are their own partner), counted exactly by real-root
      isolation, has the parity of m. G1 and G2 hold for every real
      nearest-neighbour chain; they check the hypotheses, not the conclusion.
  G3  On the uniform chain m == N - (gcd(B+1, N+1) - 1), the XY book of F157;
      at odd N, m is even exactly at the odd seats (counted from 0).
  G4  At gamma = 1/10 and 3/10, no Krylov mode is its own partner wherever m
      is even (N = 3..7, uniform chain), so the centre-line modes above exist.
  RED A Z field of 37/100 on site 3 of the N = 5 chain (seat B = 1) keeps the
      pinned blocks free-fermion problems and breaks S h S = -h: G1 and the
      realness of G2 must FAIL, through the same builder as every other input;
      beside it the pinned-block read (a READ) shows the centre-line modes gone.
READS (printed, not gated):
  - At gamma = 7/10 the seats where a pair has already broken.
  - Pinned-block centre-line counts from the block generators (double-precision
    hit test |Re(lambda) + gamma| < 1e-12*max(1, gamma), as in
    gamma0_eigenvalue_positions.py) against 4 * 2^(m/2) * 2^blind, on the
    uniform chain and on random rational couplings, beside the exact count of
    modes that are their own partner.
  - Off the chain at N = 5 (Y-junction, star): pinned and total counts with m,
    and at the Y-junction's long-arm joint the weight of its (2,0) hits on the
    blind leaf mode times the arm through the joint (there two excitations on a
    branching graph are not free fermions, so this is a reading).
  - N = 7, seats 0 to 3 (the rest by the chain's reflection): the whole
    spectrum's centre-line count, which moves with gamma at the seats that
    hit while the pinned part does not (--full; several minutes; written to
    one_lit_seat_centre_line_full.txt).
"""

import sys
import random
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"
RESULTS = RESULTS_DIR / "one_lit_seat_centre_line.txt"
RESULTS_FULL = RESULTS_DIR / "one_lit_seat_centre_line_full.txt"
_out = None


def log(msg=""):
    print(msg)
    _out.write(msg + "\n")


I = sp.I
QQ_I = sp.QQ_I


def hopping(n, couplings, field=None):
    """Exact one-body generator part of the chain in the (p,0) block: hopping J
    between neighbours; a Z field f_l on site l enters as -2*f_l on the diagonal
    (Z_l = 1 - 2 n_l on the ket, +1 on the empty bra)."""
    h = sp.zeros(n, n)
    for b, J in enumerate(couplings):
        h[b, b + 1] = h[b + 1, b] = sp.Rational(J)
    for l, f in (field or {}).items():
        h[l, l] += -2 * sp.Rational(f)
    return h


def h_eff(h, B, g):
    P = sp.zeros(h.shape[0], h.shape[0])
    P[B, B] = 1
    return h - 2 * I * sp.Rational(g) * P


def symmetry_residual(h, B, g):
    n = h.shape[0]
    S = sp.diag(*[(-1) ** l for l in range(n)])
    He = h_eff(h, B, g)
    return sp.simplify(S * He * S + He.conjugate())


def krylov_dim(h, B):
    n = h.shape[0]
    e = sp.zeros(n, 1)
    e[B] = 1
    cols, v = [], e
    for _ in range(n):
        cols.append(v)
        v = h * v
    return sp.Matrix.hstack(*cols).rank()


def pure_loss_poly(h, B, g):
    """charpoly of i*h + 2*g*P_B in y, exact over the Gaussian rationals; its
    real roots y are the one-body eigenvalues E = -i*y (pure loss)."""
    n = h.shape[0]
    P = sp.zeros(n, n)
    P[B, B] = 1
    M = I * h + 2 * sp.Rational(g) * P
    coeffs = DomainMatrix.from_Matrix(M).convert_to(QQ_I).charpoly()
    return [QQ_I.to_sympy(c) for c in coeffs]


def self_partners(coeffs):
    """Number of real roots y > 0, with multiplicity (exact real-root isolation)."""
    y = sp.Symbol("y")
    poly = sp.Poly(sum(c * y ** (len(coeffs) - 1 - k) for k, c in enumerate(coeffs)), y)
    return sum(1 for r in sp.real_roots(poly) if r > 0)


def many_body_H(n, couplings, field=None, bonds=None):
    """XX+YY Hamiltonian (J/2)(XX+YY) per bond; the chain's bonds unless a bond list is given."""
    d = 2 ** n
    H = np.zeros((d, d))
    pairs = bonds if bonds is not None else [(b, b + 1, J) for b, J in enumerate(couplings)]
    for (i, j, J) in pairs:
        for s in range(d):
            if ((s >> i) & 1) != ((s >> j) & 1):
                H[s ^ (1 << i) ^ (1 << j), s] += float(J)
    for l, f in (field or {}).items():
        for s in range(d):
            H[s, s] += float(f) * (1 - 2 * ((s >> l) & 1))
    return H


def centre_line_hits(n, couplings, B, g, field=None, pinned_only=True, bonds=None):
    """Double-precision centre-line count, the pinned blocks only or every block (a READ)."""
    d = 2 ** n
    H = many_body_H(n, couplings, field, bonds)
    pc = [bin(s).count("1") for s in range(d)]
    zB = np.array([1 - 2 * ((s >> B) & 1) for s in range(d)])
    tol = 1e-12 * max(1.0, g)
    total = 0
    for p in range(n + 1):
        ks = [s for s in range(d) if pc[s] == p]
        for q in range(n + 1):
            if pinned_only and not (p in (0, n) or q in (0, n)):
                continue
            bs = [s for s in range(d) if pc[s] == q]
            Hp, Hq = H[np.ix_(ks, ks)], H[np.ix_(bs, bs)]
            L = -1j * (np.kron(Hp, np.eye(len(bs))) - np.kron(np.eye(len(ks)), Hq.T))
            L = L + np.diag([g * (zB[a] * zB[b] - 1) for a in ks for b in bs])
            total += int(np.sum(np.abs(np.linalg.eigvals(L).real + g) < tol))
    return total


def prediction(m, blind, selfs):
    return 4 * 2 ** (m // 2) * 2 ** blind if (m % 2 == 0 and selfs == 0) else 0


def main():
    global _out
    _out = open(RESULTS, "w", encoding="utf-8", buffering=1)
    gammas = (Fraction(1, 10), Fraction(3, 10), Fraction(7, 10))
    rng = random.Random(20261212)
    failures = []

    log("One lit seat on the XY chain: centre-line modes in the pinned blocks")
    log("=" * 66)

    log("\nUniform chain (J = 1). m = Krylov dimension of e_B, blind = N - m,")
    log("self = Krylov modes that are their own partner (pure loss, y > 0).")
    broken_at_07 = []
    table = {}
    for n in range(3, 8):
        for B in range(n):
            h = hopping(n, [1] * (n - 1))
            m = krylov_dim(h, B)
            blind = n - m
            if m != n - (gcd(B + 1, n + 1) - 1):
                failures.append(f"G3 N={n} B={B}: m={m} against the gcd law")
            selfs = []
            for g in gammas:
                if symmetry_residual(h, B, g) != sp.zeros(n, n):
                    failures.append(f"G1 N={n} B={B} g={g}")
                c = pure_loss_poly(h, B, g)
                if any(sp.im(x) != 0 for x in c):
                    failures.append(f"G2 realness N={n} B={B} g={g}")
                    selfs.append(None)
                    continue
                s = self_partners([sp.re(x) for x in c])
                if s % 2 != m % 2:
                    failures.append(f"G2 parity N={n} B={B} g={g}: self={s}, m={m}")
                selfs.append(s)
                if m % 2 == 0 and g in (Fraction(1, 10), Fraction(3, 10)) and s != 0:
                    failures.append(f"G4 N={n} B={B} g={g}: self={s} with m even")
            if m % 2 == 0 and selfs[2] != 0:
                broken_at_07.append((n, B, selfs[2]))
            table[(n, B)] = (m, blind, selfs)
            log(f"  N={n} B={B}: m={m} blind={blind}  self at gamma 1/10, 3/10, 7/10 = {selfs}")
    odd_even_seats = all(
        (table[(n, B)][0] % 2 == 0) == (B % 2 == 1) for n in (3, 5, 7) for B in range(n))
    if not odd_even_seats:
        failures.append("G3 odd N: m even is not exactly the odd seats")
    log(f"\nG3 at odd N, m even exactly at the odd seats: {odd_even_seats}")
    log(f"READ gamma = 7/10, m even, pairs already broken (N, B, self): {broken_at_07}")

    log("\nRED: Z field 37/100 on site 3 of the N=5 chain, seat B=1:")
    h_red = hopping(5, [1] * 4, field={3: Fraction(37, 100)})
    red_g1 = symmetry_residual(h_red, 1, Fraction(1, 10)) != sp.zeros(5, 5)
    red_g2 = any(sp.im(x) != 0 for x in pure_loss_poly(h_red, 1, Fraction(1, 10)))
    red_read = [centre_line_hits(5, [1] * 4, 1, float(g), field={3: 0.37}) for g in gammas]
    log(f"  symmetry residual nonzero: {red_g1}; pure-loss polynomial not real: {red_g2}")
    log(f"  pinned-block centre-line read at gamma 0.1, 0.3, 0.7: {red_read} (32 each without the field)")
    if not (red_g1 and red_g2):
        failures.append("RED control did not fail")

    log("\nREAD pinned-block centre-line counts (double precision) vs 4 * 2^(m/2) * 2^blind")
    log("where m is even and no Krylov mode is its own partner, else 0:")
    for n in range(3, 8):
        for B in range(n):
            m, blind, selfs = table[(n, B)]
            pred = [prediction(m, blind, s) for s in selfs]
            got = [centre_line_hits(n, [1] * (n - 1), B, float(g)) for g in gammas]
            log(f"  N={n} B={B}: m={m}  predicted {pred}  read {got}")

    log("\nREAD random rational couplings in [1/2, 3/2], two draws per N = 4, 5, 6:")
    for n in (4, 5, 6):
        for draw in range(2):
            J = [Fraction(rng.randint(5, 15), 10) for _ in range(n - 1)]
            h = hopping(n, J)
            for B in range(n):
                m = krylov_dim(h, B)
                row = []
                for g in gammas:
                    if symmetry_residual(h, B, g) != sp.zeros(n, n):
                        failures.append(f"G1 random N={n} B={B} J={J}")
                    c = pure_loss_poly(h, B, g)
                    if any(sp.im(x) != 0 for x in c):
                        failures.append(f"G2 realness random N={n} B={B} J={J}")
                        continue
                    s = self_partners([sp.re(x) for x in c])
                    if s % 2 != m % 2:
                        failures.append(f"G2 parity random N={n} B={B} J={J} g={g}")
                    pred = prediction(m, n - m, s)
                    got = centre_line_hits(n, [float(x) for x in J], B, float(g))
                    row.append(f"{pred}/{got}")
                log(f"  N={n} J={[str(x) for x in J]} B={B} m={m}: predicted/read {row}")

    log("\nREAD off the chain at N = 5 (bonds of strength 1), centre-line counts in the pinned")
    log("blocks / in every block, at gamma = 0.1, 0.3, 0.7; m from the exact Krylov rank:")
    graphs = {
        "Y-junction (centre 0, short arms 1, 2, long arm 3-4)": [(0, 1, 1), (0, 2, 1), (0, 3, 1), (3, 4, 1)],
        "star (hub 0)": [(0, 1, 1), (0, 2, 1), (0, 3, 1), (0, 4, 1)],
    }
    for name, bonds in graphs.items():
        A = sp.zeros(5, 5)
        for (i, j, J) in bonds:
            A[i, j] = A[j, i] = J
        for B in range(5):
            m = krylov_dim(A, B)
            row = [f"{centre_line_hits(5, None, B, g, bonds=bonds)}/"
                   f"{centre_line_hits(5, None, B, g, pinned_only=False, bonds=bonds)}" for g in (0.1, 0.3, 0.7)]
            log(f"  {name} B={B}: m={m}  pinned/all {row}")
    # the Y-junction's long-arm joint: its (2,0) hits live where one excitation sits in the
    # blind leaf mode e1 - e2 and the other on the arm 0-3-4, lit at its middle
    bonds = graphs["Y-junction (centre 0, short arms 1, 2, long arm 3-4)"]
    H = many_body_H(5, None, bonds=bonds)
    ks = [s for s in range(32) if bin(s).count("1") == 2]
    idx = {s: k for k, s in enumerate(ks)}
    Q = np.zeros((len(ks), 3))
    for c, x in enumerate((0, 3, 4)):
        Q[idx[(1 << 1) | (1 << x)], c] = 1 / np.sqrt(2)
        Q[idx[(1 << 2) | (1 << x)], c] = -1 / np.sqrt(2)
    for g in (0.1, 0.7):
        L = -1j * H[np.ix_(ks, ks)] + np.diag([-2 * g * ((s >> 3) & 1) for s in ks])
        w, V = np.linalg.eig(L)
        for k in range(len(w)):
            if abs(w[k].real + g) < 1e-12 * max(1.0, g):
                v = V[:, k] / np.linalg.norm(V[:, k])
                log(f"  Y-junction B=3, block (2,0), gamma={g}: lambda = {w[k]:.6f}, weight on"
                    f" (e1 - e2)/sqrt2 times the arm 0-3-4: {np.linalg.norm(Q.T @ v) ** 2:.15f}")

    log("\n" + ("ALL GATES PASS" if not failures else "FAILURES:\n  " + "\n  ".join(failures)))
    _out.close()

    if "--full" in sys.argv:
        _out = open(RESULTS_FULL, "w", encoding="utf-8", buffering=1)
        log("N=7 uniform chain, whole spectrum, centre-line count at gamma = 0.1, 0.3, 0.7")
        log("(double precision, |Re(lambda) + gamma| < 1e-12*max(1, gamma)); a READ:")
        for B in (0, 1, 2, 3):
            log(f"  B={B}: {[centre_line_hits(7, [1] * 6, B, g, pinned_only=False) for g in (0.1, 0.3, 0.7)]}")
        _out.close()
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
