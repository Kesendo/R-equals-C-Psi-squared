# r90_frozen_divisor_gate.py
#
# Gate for docs/proofs/PROOF_R90_FROZEN_DIVISOR.md: the R90-locus frozen
# divisor (J-independent corner-block eigenvalues at lambda = -4*gbar with
# multiplicity floor(N/2), proved by the tauQ pencil argument).
#
# Checks (all must pass; prints "R90 frozen divisor gate: ALL GREEN"):
#   G0  block builder cross-check against the framework Liouvillian (N=4)
#   G1  the mirror identity tauQ (M + 4gbar) tauQ = -(M + 4gbar) + 8gbar P_diag
#       on the locus, machine zero (N = 4, 5, 6); antilinear variant must FAIL
#   G2  corner-block frozen census: multiplicity floor(N/2) at lambda = -4gbar
#       for J in {0.6, 1.0, 2.3} (N = 3..6); plus the FULL (p,q) block census at
#       N = 4, 5, 6 against both roots, on the non-uniform census profile
#       r90_profile: exactly the four corner blocks carry floor(N/2), each at the
#       root its fold parity selects, all others none (Heisenberg); plus G2c, the
#       same census on the XY chain, where the confinement is GONE (more blocks
#       carry, each the whole floor(N/2)); plus G2d, the uniform profile, also on
#       the locus, where the orbit sums T_2 and T_{N-2} commute with H exactly and
#       carry the two roots into every block holding their cells
#   G3  the pencil kernel dim(ker of (E', K_{D-})) on O+ equals floor(N/2)
#   G4  eigenvector predictions: v_D = 0 and tauQ-even O-part (machine zero);
#       plus dim(ker K cap anti-diagonal of O) = 1 at even N, 0 at odd (N = 3..8)
#   G5  partial balance yields nothing (N = 5 with the middle off the common
#       mean; N = 6 with two of three pair sums equal)
#   G6  N=3 closed form (sympy, exact): det(-2g2 I - M_(1,2)) =
#       512 J^4 (g1+g3)^2 (g1+g3-2g2) (4J^2 + (g1+g3)(g1+g3-2g2))
#   G7  N=6 exact arithmetic (Gaussian rationals): on-locus 36x36 corner det
#       is exactly zero; transverse vanishing order is 3
#   G8  the cofactor theorem (proof doc Section 6):
#       (a) exact Gaussian-rational: coeff of eps^m of det(eps I - Mtilde)
#           equals (-1)^N (4 gbar)^ceil(N/2) det((X P_{O+} X)|_{V-}) at N=4,5
#           (Heisenberg, non-AP locus profile, rational J); float check XY N=4
#       (b) symbolic N=3 corner cofactor = 2^12 gbar^2 J^4 (3J^2 - d1^2)
#       (c) leading coefficient det((K P_{O+} K)|_{V-}) nonzero, N = 3..10,
#           Heisenberg and XY
#   G9  the two boundary clocks (proof doc Section 7):
#       (a) SE eigenbasis identification: Heis = DCT-II (lam_k = 4cos(k pi/N)
#           + N - 5, u_k(a) ~ cos((2a-1)k pi/(2N))), XY = DST-I
#           (lam_k = 4cos(k pi/(N+1)), u_k(a) ~ sin(a k pi/(N+1))), N = 3..10
#       (b) BB^T = (1-1/M) 11^T/N + (I+R)/(2M), M = N (Heis) / N+1 (XY);
#           G = B^T B spectrum {1, 1/M x (ceil(N/2)-1), 0};
#           pdet(G) = M^{-floor((N-1)/2)}
#       (c) D_N = (-1)^{N(N-1)/2} prod (lam_i-lam_j)^2 M^{-floor((N-1)/2)}
#           against the direct determinant, N = 3..10 both chains
#       (d) exact rational assembly at the uniform point (N = 4, 5 Heisenberg,
#           sympy discriminant); uniform corner multiplicity = floor(N/2) at
#           every sampled J (N = 3..6)
#   G10 the J-valuation ladder (proof doc Section 6, last consequence):
#       (a) exact discriminators: ord_J of the cofactor = 18 at N=6
#           (= 2 floor(N/2) ceil(N/2), not 16 = 4(N-2)) and = 24 at N=7
#           (not 20), Gaussian-rational at J = 1/1000 vs 1/2000
#       (b) the exact second-order rung: rank(P_anti K P_{D-}) = 1 at even N,
#           0 at odd N (only the distance-1 middle pair is one hop from the
#           anti-diagonal), N = 4..7
#   G11 the valuation law (proof doc Section 8), integer-exact:
#       (a) Lemma 7 (the level grading ell = distance to the anti-diagonal):
#           no Y entry across two levels, J^0 part level-diagonal, N = 3..10
#           both chains; Lemma 8 (the level census) against the closed form
#       (b) Lemma 9 (the transport bound): exhaustively over ALL maximal row
#           sets, ord_J det Y_I >= its transport bound, the bound is >=
#           floor(N^2/4) for every row set, and the measured minimum over row
#           sets is exactly floor(N^2/4) (N = 3..6)
#       (c) the theorem: ord_J det((X P_{O+} X)|_{V-}) = 2 floor(N^2/4),
#           N = 3..10, Heisenberg and XY
#       (d) the per-pair law: ord_J S_(c,c') = d_c + d_c' on the D- Schur
#           complement, all pairs, N = 3..7
#       (e) the corollary: at J = 0 the frozen root carries 2 floor(N/2), twice
#           the generic multiplicity, so exactly floor(N/2) modes depart
#           (float census; (a)-(d) and (f)-(g) are integer/Fraction exact)
#       (f) Lemma 6 entry by entry, (X P_{O+} X)|_{V-} = Y^T D Y against an
#           independent cell-basis build; and the generality of the hypothesis:
#           a third h (non-uniform R-symmetric bonds, arbitrary R-symmetric
#           diagonal) obeys the same grading and the same valuation, N = 4..6
#       (g) the reduction of the open half: the leading Schur matrix is a
#           positive-weight real Gram matrix of the ghat vectors, hence
#           positive semidefinite, and it is positive definite at N = 4..6
#   G12 the exceptional couplings (proof doc Section 9), exact:
#       (a) N=3 over Q(sqrt(3)): the kernel dimensions of Mtilde, Mtilde^2,
#           Mtilde^3 at J* = d1/sqrt(3) are (1, 2, 2) for three profiles, i.e.
#           geometric 1, algebraic 2, one block of size exactly 2; a
#           non-exceptional control gives (1, 1, 1)
#       (b) N=4 at a profile with a RATIONAL exceptional coupling: (2, 3, 3)
#           against (2, 2, 2) at both neighbouring couplings, with the
#           algebraic count confirmed a second time from the characteristic
#           polynomial (two independent routes)
#       (c) the taxed stratum reaches size three, and the chain decides where.
#           XY: the next coefficient carries the whole factor of q(0)
#           (sympy at N = 3 and N = 4), and
#           (1,2,3,3) at N = 3, (2,3,4,4) at N = 4 on (1,3/2,1/2,1), J* = 1/2,
#           and on (2,2,0,0), J* = 4/sqrt(5). Heisenberg: the two coefficients
#           share only a monomial (sympy, N = 3), and at N = 3 the second
#           coincidence sits at d^2 = 12 gbar^2 (a negative rate): (1,2,3,3) at
#           (1+2sqrt3, 1, 1-2sqrt3), J* = 2; at non-negative rates it sits at
#           (0,2,0,2), J* = 1, (2,3,4,4) with charpoly 4, its closed forms
#           symbolically; the N = 4 gcd a monomial; controls J = 1/2, 2 semisimple, (1,3,1,3) and
#           (2,2,0,0) a 2x2; and N = 5 (1,0,1,2,1) at J* = 1, a 2x2
#   G13 the counting question (proof doc Section 12), exact Sturm counts of the
#       real nonzero roots: 1 pair at N=3 (both profiles), 2 at N=4, 2 at N=5,
#       and 2 versus 4 for two generic N=6 profiles, so the count is NOT a
#       function of N
#   G14 the pointed grading (proof doc Section 8.1): chi_x admissible and
#       constant on every parity basis vector (N = 3..9); chi_x(c,c) =
#       max(d_c, d_x) = the L1 walk length; the census collapse
#       F_j = [chi_x(c,c) >= j]; the order law ord = max(d_c, d_x) for
#       every (cell, pair); each support = the interval between that
#       pair's own sites; and the strict nesting giving triangularity
#   G15 the index reading (proof doc Section 3.1): trace(tauQ) = the fixed-cell
#       count = dim(+) - dim(-) = N (N = 3..10); and the physics taken away:
#       a RANDOM tauQ-odd matrix keeps the whole effect (kernel N bare,
#       floor(N/2) with the even defect), while a NOT-odd one keeps nothing
#   G16 the zero-mean stratum gbar = 0 (proof doc Sections 5, 6, 9, 12): the
#       corner count N against floor(N/2), semisimple at both, exact over GF(p)
#       at two primes; the whole-block oddness that is the mechanism; the two
#       block-grid mirrors and their C(N,p) fixed cells on both chains; the
#       opened census (Heisenberg N = 4, 5, 6; XY N = 4, 5); and the stratum's
#       OWN exceptional coupling J* = 2/75 at N = 3, where the Jordan block has
#       size three
#   G17 the XY sector split (proof doc Section 9.1), exact: U = gauge-signed
#       transpose commutes with Mtilde on XY and with tauQ, not on Heisenberg
#       (N = 3..7); U = -1 holds no diagonal cell, trace(tauQ|U=-1) =
#       floor(N/2) (N = 3..10); det(Mtilde|U=+1) = C_N gbar^ceil(N/2)
#       z^(2 floor(N^2/4)), offset-free (N = 3..6); Mtilde|U=-1 = [[0,A],[B,0]]
#       with a charpoly in eps^(floor(N/2)+2k), and off the locus the pairing
#       breaks, except at N = 4, where it survives at every profile (N = 3..7);
#       and the explicit size-three chain at N = 4, J* = 1/2, its eigenvector
#       isotropic; and at N = 4 the U = -1 charpoly symbolically in all four
#       rates, even in eps, with its constant term in closed form; and at
#       gbar = 0 the whole block's charpoly in eps^(N+2k) on both chains
#       (N = 3, 4, 5), which the even defect at gbar != 0 breaks
#   G18 the U = -1 sector is two free fermions (proof doc Section 9.2), exact:
#       in rho' = rho Sigma it is Lambda^2(C^N) with generator X -> mX + Xm,
#       m = z h - 2 Delta, entry-wise at random rational profiles on and off
#       the locus (N = 3..7), the Heisenberg chain as the control; Sigma R m
#       R Sigma = -m exactly on the locus and not off it; at N = 4 the Hodge
#       star anticommutes with the sector (traceless m), and does not once a
#       trace is added; and the Jordan structure at the frozen root predicted
#       from the Jordan form of m (Clebsch-Gordan) against the exact kernel
#       dimensions of the whole corner block at four points, two of them the
#       nilpotent-m points in the number field Q(t, s) at N = 4 (blocks 5+1)
#       and N = 5 (blocks 7+3), at non-negative rates, and the one exception at
#       zero (m with J_2(0), nothing arrives); L|(2,0) + 4 gbar = D_m built from
#       the spin chain, so the sector is the block (2,0), which at the uniform
#       point carries the root exactly floor(N/2) times
#   G19 which Heisenberg profiles carry a larger block (proof doc Section 9.3):
#       q(0) free of gbar and the next coefficient linear in gbar^2 (N = 4, 5,
#       6); N = 4 decided exactly, the only 3x3 at non-negative rates being
#       (0,2,0,2) and its mirror, a tangency (resultant cells, rational samples,
#       the local margins -2e and -9e^2/4), and a 4x4 there only over C
#       (degree-16 factor, no real root) or at gbar = 0 (the cubic); N = 5, 3x3
#       at strictly positive rates on two offset directions, the d1 = 0 family
#       (the next coefficient vanishing identically in gbar; two 2x2 blocks at
#       the two mean rates read, exact over Q(sqrt5, i)), and the 4x4
#       on the degree-118 factor, five real carriers at non-negative rates,
#       certified mod two primes for the whole Galois orbit; N = 6, a 3x3 at
#       strictly positive rates; N = 6, 7, the stored coefficient tables and the
#       5x5 carriers found by simulations/heisenberg_frozen_root_blocks.py (four
#       at N = 6, two at N = 7, stored to 140 digits by its refine mode), each
#       checked against the tables and read by the precision law
#   G20 a real nilpotent m at every N computed (proof doc Section 9.2): at N = 6
#       the integer profile (3,1,4,2,5,3), J = 1, m nilpotent exactly and the
#       blocks 9+5+1 read exactly off the whole corner block; the continuant
#       equal to m's characteristic polynomial symbolically (N = 3..8); one real root per N = 3..12,
#       certified by the Krawczyk test on a real box (the moved box failing);
#       the system even under u -> -u, symbolically (N = 3..8)
#
# Runtime: about 4 minutes. Standalone except G0 (imports framework once).
import sys
import math
import random
from fractions import Fraction
from itertools import combinations

import numpy as np

random.seed(2026)
FAILURES = []


def check(name, ok, detail=""):
    status = "ok" if ok else "FAIL"
    print(f"  [{status}] {name}" + (f"  ({detail})" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------- shared builders (site 0 = leftmost bit) ----------

def build_H(N):
    """Heisenberg XXX open chain, J = 1, Pauli convention (XX+YY+ZZ per bond)."""
    d = 2 ** N
    H = np.zeros((d, d))
    for a in range(N - 1):
        pa, pb = N - 1 - a, N - 2 - a
        for i in range(d):
            ba, bb = (i >> pa) & 1, (i >> pb) & 1
            H[i, i] += (1.0 if ba == bb else -1.0)
            if ba != bb:
                H[i ^ (1 << pa) ^ (1 << pb), i] += 2.0
    return H


def build_H_xy(N):
    """XY open chain, J = 1, Pauli convention (XX+YY per bond): build_H without the
    ZZ diagonal. Same hop amplitude, so the (1,1) corner sees exactly the h that
    corner_pieces(..., zz=False) builds; what changes is every OTHER block."""
    H = build_H(N)
    np.fill_diagonal(H, 0.0)
    return H


def corner_pieces(N, gl, zz=True):
    """(1,1) block in the cell basis (a,b): K (J=1 Hamiltonian part) and
    Gamma (rate matrix, diagonal; Gamma[(a,b)] = g_a + g_b off-diagonal, 0 on
    the diagonal cells). L_block(J) = J*K - 2*Gamma. zz=False drops the ZZ
    diagonal of h (the XY chain): the theorem needs only h real, symmetric,
    R-invariant."""
    Hfull = build_H(N)
    basis = [1 << (N - 1 - a) for a in range(N)]
    h = np.array([[Hfull[basis[a], basis[b]] for b in range(N)] for a in range(N)])
    if not zz:
        np.fill_diagonal(h, 0.0)
    n2 = N * N
    K = np.zeros((n2, n2), dtype=complex)
    G = np.zeros((n2, n2))
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                K[r, c * N + b] += -1j * h[a, c]
                K[r, a * N + c] += 1j * h[c, b]
            if a != b:
                G[r, r] = gl[a] + gl[b]
    return K, G


def general_block(N, gl, J, p, q, Hbuild=build_H):
    """Any joint-popcount block (p,q), for the census controls. Hbuild selects the
    chain: build_H (Heisenberg, the default and the one Section 5's census runs on)
    or build_H_xy."""
    d = 2 ** N
    H = Hbuild(N) * J
    cells = [(i, j) for i in range(d) for j in range(d)
             if bin(i).count('1') == p and bin(j).count('1') == q]
    idx = {c: k for k, c in enumerate(cells)}
    n = len(cells)
    M = np.zeros((n, n), dtype=complex)
    for a2, (i, j) in enumerate(cells):
        for k in range(d):
            if H[i, k] != 0 and (k, j) in idx:
                M[a2, idx[(k, j)]] += -1j * H[i, k]
            if H[k, j] != 0 and (i, k) in idx:
                M[a2, idx[(i, k)]] += 1j * H[k, j]
        t = i ^ j
        M[a2, a2] += -2 * sum(gl[m] for m in range(N) if (t >> (N - 1 - m)) & 1)
    return M


def frozen_count_at(Mfun, target, J_list=(0.6, 1.0, 2.3), tol=1e-9):
    """Number of eigenvalues equal to `target` at every J in J_list."""
    counts = [int(np.sum(np.abs(np.linalg.eigvals(Mfun(J)) - target) < tol))
              for J in J_list]
    return min(counts), counts


def tauQ_perm(N):
    n2 = N * N
    TQ = np.zeros((n2, n2))
    for a in range(N):
        for b in range(N):
            TQ[(N - 1 - b) * N + (N - 1 - a), a * N + b] = 1.0
    return TQ


def r90_profile(N, tg=0.18):
    """A non-AP R90-fixed profile: every reflection pair sums to tg = 2*gbar.
    The default gbar = 0.09 is what G1-G14 run on. tg is a parameter and not a
    constant because gbar = 0 is a point of the locus in its own right (the rates
    are nowhere asked to be positive): there the even defect 4*gbar*P_D vanishes
    and the count changes, which is what G16 measures."""
    half = [0.04, 0.06, 0.07][:N // 2]
    return half + ([tg / 2] if N % 2 else []) + [tg - g for g in reversed(half)]


# ---------- G0: cross-check the block builder against the framework ----------

print("G0  block builder vs framework Liouvillian (N=4, generic gammas)")
sys.path.insert(0, 'simulations')
import framework as fw  # noqa: E402
gl0 = [0.04, 0.09, 0.05, 0.13]
cs = fw.ChainSystem(N=4, gamma_0=0.05, J=1.0, H_type='heisenberg')
Lfw = fw.lindbladian_z_dephasing(cs.H * 0.83, np.array(gl0))
d = 16
cells = [i * d + j for i in range(d) for j in range(d)
         if bin(i).count('1') == 1 and bin(j).count('1') == 1]
sub = Lfw[np.ix_(cells, cells)]
K0, G0m = corner_pieces(4, gl0)
own = 0.83 * K0 - 2 * G0m
# cell orders coincide: both enumerate (i,j) with ascending i then j, and the
# corner basis (a,b) maps to i = e_a, j = e_b with a ascending = i descending;
# align via the basis map before comparing.
basis = [1 << (4 - 1 - a) for a in range(4)]
order = sorted(range(16), key=lambda r: (basis[r // 4], basis[r % 4]))
own_sorted = own[np.ix_(order, order)]
check("corner block equals framework sub-block", np.max(np.abs(own_sorted - sub)) < 1e-12,
      f"max dev {np.max(np.abs(own_sorted - sub)):.1e}")

# ---------- G1: the mirror identity ----------

print("G1  mirror identity on the locus (linear tauQ; antilinear must fail)")
for N in (4, 5, 6):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    K, G = corner_pieces(N, gl)
    M = 0.83 * K - 2 * G
    TQ = tauQ_perm(N)
    Pd = np.zeros((N * N, N * N))
    for a in range(N):
        Pd[a * N + a, a * N + a] = 1.0
    Mc = M + 4 * gbar * np.eye(N * N)
    lin = np.max(np.abs(TQ @ Mc @ TQ - (-Mc + 8 * gbar * Pd)))
    anti = np.max(np.abs(TQ @ Mc.conj() @ TQ - (-Mc + 8 * gbar * Pd)))
    check(f"N={N} linear identity", lin < 1e-12, f"residual {lin:.1e}")
    check(f"N={N} antilinear variant fails", anti > 1e-2, f"residual {anti:.1e}")

# ---------- G2: frozen census ----------

print("G2  corner-block multiplicity floor(N/2) at -4*gbar; full (p,q) census")
for N in (3, 4, 5, 6):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    K, G = corner_pieces(N, gl)
    mmin, counts = frozen_count_at(lambda J: J * K - 2 * G, -4 * gbar)
    check(f"N={N} corner multiplicity = {N // 2}", mmin == N // 2, f"counts {counts}")
# G2a2: the FULL block census, not one control block. Over every joint-popcount
# block (p,q), count eigenvalues at BOTH frozen roots (-4gbar, and its one-sided
# fold image 4gbar-2sigma). Expected: exactly the four corner blocks p,q in
# {1, N-1} carry floor(N/2), with the root selected by the parity of how many
# one-sided folds separate the block from (1,1) (each fold sends r -> -r-2sigma);
# every other block carries nothing at either root.
for N in (4, 5, 6):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    sig = sum(gl)
    m = N // 2
    roots = (-4 * gbar, 4 * gbar - 2 * sig)
    bad = []
    for p in range(N + 1):
        for q in range(N + 1):
            got = [N * N, N * N]
            for J in (0.6, 1.0, 2.3):
                ev = np.linalg.eigvals(general_block(N, gl, J, p, q))
                for t, r in enumerate(roots):
                    got[t] = min(got[t], int(np.sum(np.abs(ev - r) < 1e-9)))
            corner = p in (1, N - 1) and q in (1, N - 1)
            # number of one-sided folds from (1,1): one per index sitting at N-1
            folds = (p == N - 1) + (q == N - 1)
            want = [0, 0]
            if corner:
                want[folds % 2] = m
            if abs(roots[0] - roots[1]) < 1e-12:      # N = 4: the roots coincide
                if got != ([m, m] if corner else [0, 0]):
                    bad.append((p, q, got))
            elif got != want:
                bad.append((p, q, got, want))
    check(f"N={N} full (p,q) census: only the four corners, root by fold parity",
          not bad, f"deviations {bad}")
# G2b: XY variant (h without the ZZ diagonal): same multiplicity
for N in (4, 5):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    Kxy, Gxy = corner_pieces(N, gl, zz=False)
    mmin, counts = frozen_count_at(lambda J: J * Kxy - 2 * Gxy, -4 * gbar)
    check(f"N={N} XY corner multiplicity = {N // 2}", mmin == N // 2, f"counts {counts}")
# G2c: the census is a HEISENBERG statement (found 2026-07-25 by the Object Manager
# witness FrozenDivisorWitness, which reads the same counts by exact GF(p) ranks).
# G2a2 above shows the confinement to the four corners on the Heisenberg chain. Drop
# the ZZ diagonal and the confinement is gone: the SAME root is carried at the SAME
# multiplicity floor(N/2) by many more blocks. What survives the change of chain is
# the divisor bound and the fold-parity split of the corners; "only the corners" does
# not, and Section 5 now says so. Three assertions, the middle one two-sided against
# the Heisenberg count: the corners still carry; strictly MORE blocks carry; and every
# carrier carries the whole floor(N/2), never a remnant of it.
for N in (4, 5, 6):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    sig = sum(gl)
    m = N // 2
    roots = (-4 * gbar, 4 * gbar - 2 * sig)
    carriers, partial, odd_at_root = [], [], []
    for p in range(N + 1):
        for q in range(N + 1):
            got = [N * N, N * N]
            for J in (0.6, 1.0, 2.3):
                ev = np.linalg.eigvals(general_block(N, gl, J, p, q, build_H_xy))
                for t, r in enumerate(roots):
                    got[t] = min(got[t], int(np.sum(np.abs(ev - r) < 1e-9)))
            if got[0] or got[1]:
                carriers.append((p, q, got))
                if max(got) != m:
                    partial.append((p, q, got))
                if got[0] and (p + q) % 2:
                    odd_at_root.append((p, q, got))
    corners = [c for c in carriers if c[0] in (1, N - 1) and c[1] in (1, N - 1)]
    check(f"N={N} XY: the four corners still carry floor(N/2) = {m}",
          len(corners) == 4 and all(max(c[2]) == m for c in corners),
          f"corners {corners}")
    # The counts the documents quote, pinned here so a profile change cannot move them
    # silently. A carrier is a block carrying EITHER root; the -4gbar half is listed
    # separately because the prose distinguishes the two.
    want_carriers = {4: 9, 5: 24, 6: 21}[N]
    want_at_root = {4: 9, 5: 12, 6: 15}[N]
    at_root = [c for c in carriers if c[2][0]]
    check(f"N={N} XY: MORE than the four corners carry (the confinement is Heisenberg-only)",
          len(carriers) > 4 and len(carriers) == want_carriers and len(at_root) == want_at_root,
          f"{len(carriers)} carrying blocks (want {want_carriers}), of which {len(at_root)} "
          f"at -4gbar (want {want_at_root}); corners are 4")
    check(f"N={N} XY: every carrier carries the WHOLE floor(N/2), and -4gbar only on p+q even",
          not partial and not odd_at_root,
          f"partial {partial}, odd-at-root {odd_at_root}")
# G2d: the confinement of G2a2 is a reading on the census profile, not a law of the locus.
# The uniform profile lies on the locus (gbar != 0), and there the orbit sums T_s of
# PROOF_UNIFORM_LAW Lemma A1 (the sum of every cell at Hamming s in a block) commute with
# the Heisenberg H, so with uniform rates each is an eigenmode at -2 s gbar: T_2 at
# -4gbar and T_{N-2} at the fold root (4 - 2N) gbar, in every block holding such cells.
# Exact part: [H, T_s] = 0 on every block, integer arithmetic; it is the law, and the
# census part reads it with G2a2's own eigenvalue window. Census part: at the uniform
# profile every block the T_s predict carries the root, so more than the four corners do.
for N in (4, 5, 6):
    d = 2 ** N
    Hi = np.rint(build_H(N)).astype(np.int64)
    assert np.array_equal(Hi, build_H(N))
    pc = [bin(i).count('1') for i in range(d)]
    ham = np.array([[bin(i ^ j).count('1') for j in range(d)] for i in range(d)])
    worst, predicted = 0, {0: set(), 1: set()}
    for p in range(N + 1):
        for q in range(N + 1):
            blk = np.outer(np.array(pc) == p, np.array(pc) == q)
            for t, s in enumerate((2, N - 2)):
                Ts = (blk & (ham == s)).astype(np.int64)
                if Ts.any():
                    worst = max(worst, int(np.abs(Hi @ Ts - Ts @ Hi).max()))
                    predicted[t].add((p, q))
    check(f"N={N} [H, T_s] = 0 exactly on every block, s = 2 and N - 2 (Lemma A1)", worst == 0,
          f"max |[H, T_s]| = {worst}")
    gbar = 0.09
    gl = [gbar] * N
    roots = (-4 * gbar, (4 - 2 * N) * gbar)
    carriers, missing = set(), []
    for p in range(N + 1):
        for q in range(N + 1):
            got = [N * N, N * N]
            for J in (0.6, 1.0, 2.3):
                ev = np.linalg.eigvals(general_block(N, gl, J, p, q))
                for t, r in enumerate(roots):
                    got[t] = min(got[t], int(np.sum(np.abs(ev - r) < 1e-9)))
            if got[0] or got[1]:
                carriers.add((p, q))
            for t in (0, 1):
                if (p, q) in predicted[t] and not got[t]:
                    missing.append((p, q, t))
    union = predicted[0] | predicted[1]
    want = {4: 9, 5: 24, 6: 21}[N]
    check(f"N={N} uniform profile: the carriers are exactly the T_s blocks, {len(carriers)} (want {want}, > 4)",
          not missing and carriers == union and len(carriers) == want,
          f"missing {missing}, unexplained {sorted(carriers - union)}")
# ---------- G3 + G4: pencil kernel dims and eigenvector form ----------

print("G3/G4  pencil kernel dims; v_D = 0 and tauQ-even O-part")
for N in (4, 5, 6):
    gl = r90_profile(N)
    gbar = sum(gl) / N
    n2 = N * N
    K, G = corner_pieces(N, gl)
    O = [a * N + b for a in range(N) for b in range(N) if a != b]
    D = [a * N + a for a in range(N)]
    TQ = tauQ_perm(N)

    def parity_basis(idx, sign):
        sub = TQ[np.ix_(idx, idx)]
        w, V = np.linalg.eigh(sub)
        return V[:, np.abs(w - sign) < 1e-9]

    Op = parity_basis(O, +1)
    Dm = parity_basis(D, -1)
    Ep = (K - 2 * G + 4 * gbar * np.eye(n2))[np.ix_(O, O)]
    A = np.vstack([Ep @ Op, Dm.conj().T @ K[np.ix_(D, O)] @ Op])
    s = np.linalg.svd(A, compute_uv=False)
    null = int(np.sum(s < 1e-9 * max(1, s[0])))
    check(f"N={N} pencil kernel dim = {N // 2}", null == N // 2, f"dim {null}")

    M = 1.7 * K - 2 * G
    w, V = np.linalg.eig(M)
    idx = [i for i in range(n2) if abs(w[i] - (-4 * gbar)) < 1e-8]
    ok_D, ok_par = True, True
    for i in idx:
        v = V[:, i]
        ok_D &= np.linalg.norm(v[D]) < 1e-8
        vO = np.zeros(n2, dtype=complex)
        vO[O] = v[O]
        ok_par &= np.linalg.norm(vO - TQ @ vO) < 1e-8 * np.linalg.norm(vO)
    check(f"N={N} frozen eigenvectors: v_D = 0, tauQ-even", ok_D and ok_par)

# G4b: the placement side claim (Section 9, first bullet): the frozen modes are
# not built out of ker(ad_H). dim(ker K cap span of the anti-diagonal cells OF O,
# i.e. (a, Ra) with a != Ra) is 1 at even N and 0 at odd N, far below floor(N/2).
# (Note the reading matters: including the odd-N centre cell, which is diagonal
# and not in O, would give 1 at every N.)
for N in range(3, 9):
    K, _ = corner_pieces(N, [0.0] * N)
    idx = [a * N + (N - 1 - a) for a in range(N) if a != N - 1 - a]
    E = np.zeros((N * N, len(idx)), dtype=complex)
    for j, i in enumerate(idx):
        E[i, j] = 1.0
    s = np.linalg.svd(K @ E, compute_uv=False)
    nul = int(np.sum(s < 1e-10 * max(1.0, s[0])))
    want = 1 if N % 2 == 0 else 0
    check(f"N={N} dim(ker K cap anti-diagonal of O) = {want}", nul == want,
          f"dim {nul}, floor(N/2) = {N // 2}")

# ---------- G5: partial balance yields nothing ----------

print("G5  partial balance yields nothing")
gl = [0.04, 0.06, 0.05, 0.12, 0.14]        # s1 = s2 = 0.18, middle off the mean
gbar_c = 0.09                               # the would-be common mean rate scale
K, G = corner_pieces(5, gl)
mmin, counts = frozen_count_at(lambda J: J * K - 2 * G, -2 * 0.18)
check("N=5 s1=s2 but middle off: none", mmin == 0, f"counts {counts}")
gl = [0.04, 0.06, 0.09, 0.11, 0.12, 0.14]  # s1 = s2 = 0.18, s3 = 0.20
K, G = corner_pieces(6, gl)
mmin, counts = frozen_count_at(lambda J: J * K - 2 * G, -2 * 0.18)
check("N=6 two of three pairs: none", mmin == 0, f"counts {counts}")

# ---------- G6: N=3 closed form, exact ----------

print("G6  N=3 closed form (sympy exact, block (1,2))")
import sympy as sp  # noqa: E402
g1, g2, g3, Js, lam = sp.symbols('g1 g2 g3 J lam')
glist = [g1, g2, g3]
X = sp.Matrix([[0, 1], [1, 0]])
Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
Z = sp.Matrix([[1, 0], [0, -1]])
I2 = sp.eye(2)


def kron3(a, b, c):
    return sp.Matrix(np.kron(np.kron(np.array(a.tolist(), dtype=object),
                                     np.array(b.tolist(), dtype=object)),
                             np.array(c.tolist(), dtype=object)))


Hs = sp.zeros(8, 8)
for (a, b) in ((0, 1), (1, 2)):
    for P in (X, Y, Z):
        m = [I2, I2, I2]
        m[a] = P
        m[b] = P
        Hs += Js * kron3(*m)
cells = [(i, j) for i in range(8) for j in range(8)
         if bin(i).count('1') == 1 and bin(j).count('1') == 2]
n = len(cells)
Ms = sp.zeros(n, n)
for a2, (i, j) in enumerate(cells):
    for b2, (k, l) in enumerate(cells):
        v = -sp.I * (Hs[i, k] * (1 if j == l else 0) - (1 if i == k else 0) * Hs[l, j])
        if a2 == b2:
            t = i ^ j
            v += -2 * sum(glist[m2] for m2 in range(3) if (t >> (2 - m2)) & 1)
        Ms[a2, b2] = v
detv = sp.expand((-2 * g2 * sp.eye(n) - Ms).det(method='berkowitz'))
closed = 512 * Js**4 * (g1 + g3)**2 * (g1 + g3 - 2 * g2) * \
    (4 * Js**2 + (g1 + g3) * (g1 + g3 - 2 * g2))
check("det(-2 g2 I - M_(1,2)) equals the closed form",
      sp.simplify(detv - sp.expand(closed)) == 0)

# ---------- G7: N=6 exact arithmetic ----------

print("G7  N=6 exact Gaussian-rational: on-locus zero + transverse order 3")


class GQ:
    __slots__ = ('a', 'b')

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(s, o):
        return GQ(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        return GQ(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        return GQ(s.a * o.a - s.b * o.b, s.a * o.b + s.b * o.a)

    def __truediv__(s, o):
        dd = o.a * o.a + o.b * o.b
        return GQ((s.a * o.a + s.b * o.b) / dd, (s.b * o.a - s.a * o.b) / dd)

    def is_zero(s):
        return s.a == 0 and s.b == 0


def det_exact(M):
    n = len(M)
    M = [row[:] for row in M]
    det = GQ(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if not M[r][c].is_zero()), None)
        if piv is None:
            return GQ(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = det * GQ(-1)
        det = det * M[c][c]
        inv = GQ(1) / M[c][c]
        for r in range(c + 1, n):
            if M[r][c].is_zero():
                continue
            f = M[r][c] * inv
            for c2 in range(c, n):
                M[r][c2] = M[r][c2] - f * M[c][c2]
    return det


def corner_exact(N, gv, Jv, root):
    """root*I - L_block on the (1,1) corner, exact (rates and hops rational)."""
    Hfull = build_H(N)
    basis = [1 << (N - 1 - a) for a in range(N)]
    h = [[Fraction(int(Hfull[basis[a], basis[b]])) for b in range(N)] for a in range(N)]
    n2 = N * N
    M = [[GQ(0) for _ in range(n2)] for _ in range(n2)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                M[r][c * N + b] = M[r][c * N + b] + GQ(0, -Jv * h[a][c])
                M[r][a * N + c] = M[r][a * N + c] + GQ(0, Jv * h[c][b])
            if a != b:
                M[r][r] = M[r][r] + GQ(-2 * (gv[a] + gv[b]), 0)
    A = [[GQ(0) for _ in range(n2)] for _ in range(n2)]
    for r in range(n2):
        for c in range(n2):
            A[r][c] = GQ(-M[r][c].a, -M[r][c].b)
        A[r][r] = A[r][r] + GQ(root, 0)
    return A


tg = Fraction(9, 50)
q1, q2, q3 = Fraction(2, 50), Fraction(3, 50), Fraction(7, 100)
Jq = Fraction(5, 7)


def prof6(eps):
    return [q1, q2, q3, tg - q3, tg - q2, tg - q1 + eps]


def det6(eps):
    gv = prof6(eps)
    return det_exact(corner_exact(6, gv, Jq, -2 * tg))


v0 = det6(Fraction(0))
check("on-locus corner det exactly zero", v0.is_zero())
e1, e2 = Fraction(1, 10**6), Fraction(1, 2 * 10**6)
d1, d2 = det6(e1), det6(e2)


def mag(gq):
    return math.sqrt(float(gq.a)**2 + float(gq.b)**2)


order = math.log(mag(d1) / mag(d2)) / math.log(2.0)
check("transverse vanishing order = 3", abs(order - 3.0) < 0.01, f"order {order:.4f}")

# ---------- G8: the cofactor theorem ----------

print("G8  cofactor closed form: exact N=4,5; symbolic N=3; leading coeff N=3..10")


def tq_index(N):
    return [(N - 1 - (r % N)) * N + (N - 1 - (r // N)) for r in range(N * N)]


def vm_columns(N):
    """Unnormalized V- basis: e_r - e_{tq(r)} over tq-2-cycles (D- and O-)."""
    tq = tq_index(N)
    cols, seen = [], set()
    for r in range(N * N):
        rp = tq[r]
        if rp == r or r in seen:
            continue
        seen.add(r)
        seen.add(rp)
        cols.append((r, rp))
    return cols


def se_h_frac(N):
    h = [[Fraction(0)] * N for _ in range(N)]
    for a in range(N - 1):
        h[a][a + 1] = h[a + 1][a] = Fraction(2)
    for a in range(N):
        h[a][a] = Fraction(sum(-1 if (a == b or a == b + 1) else 1
                               for b in range(N - 1)))
    return h


def gq_matmul(A, B):
    n, k, m2 = len(A), len(B), len(B[0])
    C = [[GQ(0) for _ in range(m2)] for _ in range(n)]
    for i in range(n):
        for t in range(k):
            a = A[i][t]
            if a.is_zero():
                continue
            for j in range(m2):
                if not B[t][j].is_zero():
                    C[i][j] += a * B[t][j]
    return C


def cofactor_exact_direct(N, gv, Jv):
    """coeff of eps^m of det(eps I - Mtilde): dets at n2+1 nodes + Newton
    interpolation, exact; asserts coeffs eps^0..eps^(m-1) vanish."""
    n2, m = N * N, N // 2
    gbar = sum(gv) / N
    # corner_exact(root) returns root*I - L_block, so eps*I - Mtilde =
    # (eps - 4*gbar)*I - L_block = corner_exact(root = eps - 4*gbar)
    nodes = [Fraction(k, 7) for k in range(1, n2 + 2)]
    dets = []
    for e in nodes:
        A = corner_exact(N, gv, Jv, e - 4 * gbar)
        dets.append(det_exact(A))

    def interp(vals):
        n = len(nodes)
        dd = [list(vals)]
        for k in range(1, n):
            prev = dd[-1]
            dd.append([(prev[i + 1] - prev[i]) / (nodes[i + k] - nodes[i])
                       for i in range(n - k)])
        coeffs = [Fraction(0)] * n
        basis = [Fraction(1)] + [Fraction(0)] * (n - 1)
        for k in range(n):
            c = dd[k][0]
            for i in range(k + 1):
                coeffs[i] += c * basis[i]
            if k == n - 1:
                break
            new = [Fraction(0)] * n
            for i in range(k + 1):
                new[i + 1] += basis[i]
                new[i] += -nodes[k] * basis[i]
            basis = new
        return coeffs

    ca = interp([dv.a for dv in dets])
    cb = interp([dv.b for dv in dets])
    for k in range(m):
        assert ca[k] == 0 and cb[k] == 0, f"eps^{k} coeff nonzero"
    assert cb[m] == 0, "cofactor not real"
    return ca[m]


def cofactor_exact_formula(N, gv, Jv):
    """(-1)^N (4 gbar)^ceil(N/2) det((X P+ X)|_{V-}), exact."""
    n2 = N * N
    h = se_h_frac(N)
    gbar = sum(gv) / N
    X = [[GQ(0) for _ in range(n2)] for _ in range(n2)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                X[r][c * N + b] += GQ(0, -Jv * h[a][c])
                X[r][a * N + c] += GQ(0, Jv * h[c][b])
            if a != b:
                X[r][r] += GQ(-2 * (gv[a] + gv[b]) + 4 * gbar)
    tq = tq_index(N)
    P = [[GQ(0) for _ in range(n2)] for _ in range(n2)]
    for r in range(n2):
        if r // N == r % N:
            continue
        P[r][r] += GQ(Fraction(1, 2))
        P[r][tq[r]] += GQ(Fraction(1, 2))
    Y = gq_matmul(gq_matmul(X, P), X)
    cols = vm_columns(N)
    vm = len(cols)
    Red = [[Y[r1][c1] - Y[r1][c2] - Y[r2][c1] + Y[r2][c2]
            for (c1, c2) in cols] for (r1, r2) in cols]
    dv = det_exact(Red)
    assert dv.b == 0, "reduced det not real"
    sign = 1 if N % 2 == 0 else -1
    return sign * (4 * gbar) ** (N - N // 2) * dv.a / Fraction(2) ** vm


for N, deltas, Jv in [
    (4, [Fraction(1, 50), Fraction(-3, 100)], Fraction(9, 5)),
    (5, [Fraction(1, 50), Fraction(3, 100)], Fraction(4, 3)),
]:
    gbq = Fraction(9, 100)
    gv = [gbq + d for d in deltas] + ([gbq] if N % 2 else []) + \
         [gbq - d for d in reversed(deltas)]
    c_dir = cofactor_exact_direct(N, gv, Jv)
    c_form = cofactor_exact_formula(N, gv, Jv)
    check(f"N={N} exact cofactor = closed form", c_dir == c_form,
          f"value {c_dir}")

# G8 float check, XY N=4: formula vs product of nonzero eigenvalues route
glxy = r90_profile(4)
gbxy = sum(glxy) / 4
Kxy, Gxy = corner_pieces(4, glxy, zz=False)
Mtxy = 1.7 * Kxy - 2 * Gxy + 4 * gbxy * np.eye(16)
pxy = np.poly(np.linalg.eigvals(Mtxy))
c_dir_xy = pxy[16 - 2].real
TQ4 = tauQ_perm(4)
Pd4 = np.diag([1.0 if r // 4 == r % 4 else 0.0 for r in range(16)])
Xxy = Mtxy - 4 * gbxy * Pd4
Ppl = 0.5 * ((np.eye(16) - Pd4) + TQ4 @ (np.eye(16) - Pd4))
# V- basis (orthonormal, float)
wv, Vv = np.linalg.eigh(TQ4)
Vm4 = Vv[:, np.abs(wv + 1) < 1e-9]
c_form_xy = (4 * gbxy) ** 2 * np.linalg.det(
    Vm4.conj().T @ (Xxy @ Ppl @ Xxy) @ Vm4).real
check("N=4 XY float cofactor = closed form",
      abs(c_dir_xy - c_form_xy) < 1e-8 * abs(c_dir_xy),
      f"rel dev {abs(c_dir_xy - c_form_xy) / abs(c_dir_xy):.1e}")

# G8b: symbolic N=3 corner cofactor
g1s, g3s = sp.symbols('g1c g3c', positive=True)
gbar_s = (g1s + g3s) / 2
gl_s = [g1s, gbar_s, g3s]
h3 = sp.Matrix([[0, 2, 0], [2, -2, 2], [0, 2, 0]])
M3 = sp.zeros(9, 9)
for a in range(3):
    for b in range(3):
        r = a * 3 + b
        for c in range(3):
            M3[r, c * 3 + b] += -sp.I * Js * h3[a, c]
            M3[r, a * 3 + c] += sp.I * Js * h3[c, b]
        if a != b:
            M3[r, r] += -2 * (gl_s[a] + gl_s[b])
Mt3 = M3 + 4 * gbar_s * sp.eye(9)
epss = sp.symbols('epss')
p3 = sp.Poly(sp.expand(Mt3.charpoly(epss).as_expr()), epss)
co = p3.all_coeffs()[::-1]
d1s = (g1s - g3s) / 2
target = 2**12 * gbar_s**2 * Js**4 * (3 * Js**2 - d1s**2)
check("N=3 symbolic: eps^0 coeff zero", sp.simplify(co[0]) == 0)
check("N=3 symbolic corner cofactor = 2^12 gbar^2 J^4 (3J^2 - d1^2)",
      sp.simplify(sp.expand(co[1]) - sp.expand(target)) == 0)

# G8c: leading coefficient nonzero N=3..10, Heisenberg and XY (float)
for N in range(3, 11):
    n2 = N * N
    TQn = tauQ_perm(N)
    Pdn = np.diag([1.0 if r // N == r % N else 0.0 for r in range(n2)])
    Ppn = 0.5 * ((np.eye(n2) - Pdn) + TQn @ (np.eye(n2) - Pdn))
    wv, Vv = np.linalg.eigh(TQn)
    Vmn = Vv[:, np.abs(wv + 1) < 1e-9]
    for zz, lbl in ((True, "Heis"), (False, "XY")):
        K, _ = corner_pieces(N, [0.0] * N, zz=zz)
        Redn = Vmn.conj().T @ (K @ Ppn @ K) @ Vmn
        s = np.linalg.svd(Redn, compute_uv=False)
        check(f"N={N} {lbl} leading coeff det((K P+ K)|V-) nonzero",
              s[-1] > 1e-8 * s[0], f"smin/smax {s[-1] / s[0]:.1e}")

# ---------- G9: the two clocks ----------

print("G9  the two boundary clocks: DCT-II/DST-I, BB^T law, pdet(G), D_N, "
      "uniform assembly")


def se_h_np(N, zz=True):
    """Single-excitation h (hopping 2 + optional ZZ diagonal), float."""
    h = np.zeros((N, N))
    for a in range(N - 1):
        h[a, a + 1] = h[a + 1, a] = 2.0
    if zz:
        for a in range(N):
            h[a, a] = sum(-1 if (a == b or a == b + 1) else 1
                          for b in range(N - 1))
    return h


for zz, lbl in ((True, "Heis"), (False, "XY")):
    dev_clock = dev_bbt = dev_spec = dev_dn = 0.0
    for N in range(3, 11):
        M = N if zz else N + 1
        h = se_h_np(N, zz)
        lam, U = np.linalg.eigh(h)
        # (a) clock identification
        if zz:
            ks = np.arange(N)
            lpred = 4 * np.cos(ks * np.pi / N) + N - 5
            vecs = [np.cos((2 * np.arange(1, N + 1) - 1) * k * np.pi / (2 * N))
                    for k in ks]
        else:
            ks = np.arange(1, N + 1)
            lpred = 4 * np.cos(ks * np.pi / (N + 1))
            vecs = [np.sin(np.arange(1, N + 1) * k * np.pi / (N + 1)) for k in ks]
        for lk, v in zip(lpred, vecs):
            idx = int(np.argmin(np.abs(lam - lk)))
            v = v / np.linalg.norm(v)
            u = U[:, idx]
            dev_clock = max(dev_clock, abs(lam[idx] - lk),
                            min(np.linalg.norm(u - v), np.linalg.norm(u + v)))
        # (b) BB^T law + G spectrum + pdet
        B = U ** 2
        Rm = np.eye(N)[::-1]
        cand = (1 - 1 / M) * np.ones((N, N)) / N + (np.eye(N) + Rm) / (2 * M)
        dev_bbt = max(dev_bbt, np.max(np.abs(B @ B.T - cand)))
        G = B.T @ B
        w = np.sort(np.linalg.eigvalsh(G))[::-1]
        p = (N + 1) // 2
        dev_spec = max(dev_spec, abs(w[0] - 1),
                       float(np.max(np.abs(w[1:p] - 1 / M))),
                       float(np.max(np.abs(w[p:]))),
                       abs(float(np.prod(w[:p])) - M ** (-((N - 1) // 2))))
        # (c) D_N closed form vs direct
        K, _ = corner_pieces(N, [0.0] * N, zz=zz)
        n2 = N * N
        TQn = tauQ_perm(N)
        wv, Vv = np.linalg.eigh(TQn)
        Vmn = Vv[:, np.abs(wv + 1) < 1e-9]
        Pdn = np.diag([1.0 if r // N == r % N else 0.0 for r in range(n2)])
        Ppn = 0.5 * ((np.eye(n2) - Pdn) + TQn @ (np.eye(n2) - Pdn))
        sgn, ld = np.linalg.slogdet(Vmn.conj().T @ (K @ Ppn @ K) @ Vmn)
        disc = np.prod([(lam[i] - lam[j]) ** 2 for i in range(N)
                        for j in range(i + 1, N)])
        rhs = (-1) ** (N * (N - 1) // 2) * disc * M ** (-((N - 1) // 2))
        dev_dn = max(dev_dn, abs(ld - np.log(abs(rhs))),
                     0.0 if sgn.real * np.sign(rhs) > 0 else 1.0)
    check(f"{lbl} clock identification N=3..10", dev_clock < 1e-10,
          f"max dev {dev_clock:.1e}")
    check(f"{lbl} BB^T law N=3..10", dev_bbt < 1e-12, f"max dev {dev_bbt:.1e}")
    check(f"{lbl} G spectrum + pdet law N=3..10", dev_spec < 1e-10,
          f"max dev {dev_spec:.1e}")
    check(f"{lbl} D_N closed form N=3..10", dev_dn < 1e-8, f"max dev {dev_dn:.1e}")

# (d) exact rational assembly at the uniform point, N = 4, 5 Heisenberg
for N, Jv in ((4, Fraction(9, 5)), (5, Fraction(4, 3))):
    gbq = Fraction(9, 100)
    c_dir = cofactor_exact_direct(N, [gbq] * N, Jv)
    hs = sp.Matrix(N, N, lambda a, b: sp.Integer(int(se_h_np(N)[a, b])))
    xs = sp.symbols('xdisc')
    disc_i = sp.discriminant(hs.charpoly(xs).as_expr(), xs)
    p = (N + 1) // 2
    rhs_q = (Fraction(-1) ** N) * (4 * gbq) ** p * Jv ** (N * (N - 1)) \
        * (Fraction(-1) ** (N * (N - 1) // 2)) * Fraction(int(disc_i)) \
        / Fraction(N) ** ((N - 1) // 2)
    check(f"N={N} exact uniform cofactor = clock closed form", c_dir == rhs_q,
          f"value {c_dir}")

# uniform tightness at every sampled J
for N in (3, 4, 5, 6):
    K, G9G = corner_pieces(N, [0.07] * N)
    gbar9 = 0.07
    mmin, counts = frozen_count_at(lambda J: J * K - 2 * G9G, -4 * gbar9,
                                   J_list=(0.3, 1.0, 2.7))
    check(f"N={N} uniform corner multiplicity = {N // 2}",
          all(c == N // 2 for c in counts), f"counts {counts}")

# ---------- G10: the J-valuation ladder ----------

print("G10 J-valuation ladder: exact N=6/N=7 discriminators; second-order rung")

# (a) exact discriminator at N=6
gbq10 = Fraction(9, 100)
d10 = [Fraction(1, 50), Fraction(-3, 100), Fraction(1, 25)]
gv10 = [gbq10 + d for d in d10] + [gbq10 - d for d in reversed(d10)]
cJ1 = cofactor_exact_formula(6, gv10, Fraction(1, 1000))
cJ2 = cofactor_exact_formula(6, gv10, Fraction(1, 2000))
ordJ6 = math.log2(abs(cJ1 / cJ2))
check("N=6 exact J-valuation = 18 (2 floor(N/2) ceil(N/2)), not 16",
      abs(ordJ6 - 18) < 0.05, f"measured {ordJ6:.4f}")

# (a2) second discriminator at N=7: 24 (= 2 m (N-m)), not 20 (= 4(N-2));
# needs J deep below every delta scale (1/100 still overshoots), so 1/1000
d10b = [Fraction(1, 50), Fraction(3, 100), Fraction(-1, 25)]
gv10b = [gbq10 + d for d in d10b] + [gbq10] + [gbq10 - d for d in reversed(d10b)]
cJ1b = cofactor_exact_formula(7, gv10b, Fraction(1, 1000))
cJ2b = cofactor_exact_formula(7, gv10b, Fraction(1, 2000))
ordJ7 = math.log2(abs(cJ1b / cJ2b))
check("N=7 exact J-valuation = 24 (not 20)", abs(ordJ7 - 24) < 0.1,
      f"measured {ordJ7:.4f}")

# (b) the exact second-order rung: the D- Schur complement at order J^2 is
# -C(dagger)C with C = P_anti K P_{D-}; rank C = 1 at even N (only the
# distance-1 middle pair reaches the anti-diagonal in one hop), 0 at odd N
for N in (4, 5, 6, 7):
    K, _ = corner_pieces(N, [0.0] * N)
    n2 = N * N
    anti = [a * N + (N - 1 - a) for a in range(N) if a != N - 1 - a]
    TQ = tauQ_perm(N)
    D = [r for r in range(n2) if r // N == r % N]

    def pb(idx, sign):
        sub = TQ[np.ix_(idx, idx)]
        w2, V2 = np.linalg.eigh(sub)
        cols = V2[:, np.abs(w2 - sign) < 1e-9]
        E = np.zeros((n2, cols.shape[1]))
        E[idx, :] = cols
        return E

    Dm_b = pb(D, -1)
    Cmat = (K @ Dm_b)[anti, :]
    s = np.linalg.svd(Cmat, compute_uv=False)
    rk = int(np.sum(s > 1e-10 * max(1.0, s[0])))
    check(f"N={N} rank(P_anti K P_D-) = {1 if N % 2 == 0 else 0}",
          rk == (1 if N % 2 == 0 else 0), f"rank {rk}")

# ---------- G11: the valuation law (the walk to the anti-diagonal) ----------

print("G11 valuation law: the Gram form, the level grading, the transport count")

# Everything here is integer-exact. X is gamma-bar free, so only the
# antisymmetric part delta of the profile enters, and scaling (z, delta)
# jointly only scales the determinant: integer deltas suffice. With z := -i*J
# the matrix X(z) = z*k - 2*Delta is REAL, k = i*K the one-hop part, and
# ord_z = ord_J.

WC_DELTA = {3: [2], 4: [2, -3], 5: [2, 3], 6: [2, -3, 5], 7: [2, -3, 5],
            8: [2, -3, 5, -7], 9: [2, -3, 5, -7], 10: [2, -3, 5, -7, 11]}


def wc_delta(N):
    """Antisymmetric integer delta on the R90 locus."""
    d = [0] * N
    for i, v in enumerate(WC_DELTA[N][:N // 2]):
        d[i], d[N - 1 - i] = v, -v
    return d


def wc_se_h(N, zz=True):
    h = [[0] * N for _ in range(N)]
    for a in range(N - 1):
        h[a][a + 1] = h[a + 1][a] = 2
    if zz:
        for a in range(N):
            h[a][a] = sum(-1 if (a == b or a == b + 1) else 1
                          for b in range(N - 1))
    return h


def wc_build(N, zz=True, h=None, delta=None):
    """Y_{y,x} = u_y^T X w_x as [c0, c1] in z, with row/column levels.

    Rows: the O+ basis (anti-diagonal cells alone, off-diagonal tauQ pairs
    summed). Columns: the V- basis (tauQ pairs differenced). Levels are
    ell(a,b) = |a + b - (N+1)|, the distance of the cell to the anti-diagonal.
    h and delta override the defaults (used for the generality check).
    """
    h = wc_se_h(N, zz) if h is None else h
    delta = wc_delta(N) if delta is None else delta
    n2 = N * N
    k = [[0] * n2 for _ in range(n2)]
    dl = [0] * n2
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                k[c * N + b][r] += h[a][c]
                k[a * N + c][r] -= h[c][b]
            if a != b:
                dl[r] = delta[a] + delta[b]
    tq = [(N - 1 - r % N) * N + (N - 1 - r // N) for r in range(n2)]
    ell = [abs(r // N + r % N - (N - 1)) for r in range(n2)]
    vm, op = [], []
    for r in range(n2):
        a, b, t = r // N, r % N, tq[r]
        if t != r and r < t:
            vm.append(((r, t), (1, -1), ell[r]))
        if a == b:
            continue
        if t == r:
            op.append(((r,), (1,), ell[r]))
        elif r < t:
            op.append(((r, t), (1, 1), ell[r]))
    Y = [[[0, 0] for _ in vm] for _ in op]
    for iy, (sy, cy, _) in enumerate(op):
        for ix, (sx, cx, _) in enumerate(vm):
            c0 = c1 = 0
            for ry, ay in zip(sy, cy):
                for rx, ax in zip(sx, cx):
                    c1 += ay * ax * k[ry][rx]
                    if ry == rx:
                        c0 -= 2 * ay * ax * dl[rx]
            Y[iy][ix] = [c0, c1]
    diag_cols = [i for i, (s, _, _) in enumerate(vm) if s[0] // N == s[0] % N]
    return (Y, [lv for _, _, lv in op], [lv for _, _, lv in vm],
            [len(s) for s, _, _ in op], diag_cols)


def wc_det_int(M):
    """Bareiss fraction-free determinant of an integer matrix."""
    n = len(M)
    if n == 0:
        return 1
    M = [row[:] for row in M]
    sign, prev = 1, 1
    for c in range(n - 1):
        if M[c][c] == 0:
            piv = next((r for r in range(c + 1, n) if M[r][c] != 0), None)
            if piv is None:
                return 0
            M[c], M[piv] = M[piv], M[c]
            sign = -sign
        for r in range(c + 1, n):
            for c2 in range(c + 1, n):
                M[r][c2] = (M[r][c2] * M[c][c] - M[r][c] * M[c][c2]) // prev
            M[r][c] = 0
        prev = M[c][c]
    return sign * M[n - 1][n - 1]


def wc_det_frac(M):
    n = len(M)
    M = [row[:] for row in M]
    det = Fraction(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = -det
        det *= M[c][c]
        for r in range(c + 1, n):
            if M[r][c] == 0:
                continue
            f = M[r][c] / M[c][c]
            for c2 in range(c, n):
                M[r][c2] -= f * M[c][c2]
    return det


def wc_ord_from_values(vals, deg):
    """ord_z of the degree<=deg polynomial through (i, vals[i]), exactly."""
    if all(v == 0 for v in vals):
        return None
    m = deg + 1
    A = [[Fraction(i ** j) for j in range(m)] + [Fraction(vals[i])]
         for i in range(m)]
    for c in range(m):
        piv = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [v - f * w for v, w in zip(A[r], A[c])]
    for i in range(m):
        if A[i][m] != 0:
            return i
    return None


def wc_minor_ord(G, rowsel, colsel):
    n = len(colsel)
    vals = [wc_det_int([[G[y][x][0] + z * G[y][x][1] for x in colsel]
                        for y in rowsel]) for z in range(n + 1)]
    return wc_ord_from_values(vals, n)


def wc_gram_ord(G, nrm, ci, cj):
    """ord_z det of the (ci, cj) submatrix of G^T D G, D = 1/||u||^2."""
    n, nr = len(ci), len(nrm)
    vals = []
    for z in range(2 * n + 1):
        cI = [[G[y][x][0] + z * G[y][x][1] for y in range(nr)] for x in ci]
        cJ = [[G[y][x][0] + z * G[y][x][1] for y in range(nr)] for x in cj]
        vals.append(wc_det_frac(
            [[sum(Fraction(cI[i][y] * cJ[j][y], nrm[y]) for y in range(nr))
              for j in range(n)] for i in range(n)]))
    return wc_ord_from_values(vals, 2 * n)


def wc_transport(rows_I, cols):
    """sum_j max(0, F_j): the flow lower bound of Lemma 9."""
    top = max(list(cols) + list(rows_I))
    return sum(max(0, sum(1 for c in cols if c >= j)
                   - sum(1 for r in rows_I if r >= j))
               for j in range(1, top + 1))


# (a) Lemma 7: the level grading (no entry across two levels; the J^0 part is
#     level-diagonal), and Lemma 8: the level census against the closed form
for zz, lbl in ((True, "Heis"), (False, "XY  ")):
    far = zero = cens = 0
    for N in range(3, 11):
        G, rows, cols, nrm, _ = wc_build(N, zz)
        for y in range(len(rows)):
            for x in range(len(cols)):
                c0, c1 = G[y][x]
                d = abs(rows[y] - cols[x])
                far += 1 if (d >= 2 and (c0 or c1)) else 0
                zero += 1 if (d >= 1 and c0) else 0
        m = N // 2
        for j in range(N):
            eps = 1 if (j >= 1 and (N - 1 - j) % 2 == 0) else 0
            n_pred = 0 if j == 0 else N - j
            M_pred = 2 * m if j == 0 else N - j - eps
            cens += 0 if (sum(1 for c in cols if c == j) == n_pred and
                          sum(1 for r in rows if r == j) == M_pred) else 1
    check(f"{lbl} grading: no G entry across two levels, N=3..10", far == 0,
          f"violations {far}")
    check(f"{lbl} grading: the J^0 part is level-diagonal, N=3..10", zero == 0,
          f"violations {zero}")
    check(f"{lbl} census n_j / M_j = closed form, N=3..10", cens == 0,
          f"deviations {cens}")

# the census identity behind the bound: sum over diagonal levels = floor(N^2/4)
lvl_sum = all(sum(j for j in range(1, N) if (N - 1 - j) % 2 == 0)
              == (N * N) // 4 for N in range(3, 21))
check("sum of the diagonal levels d_c = floor(N^2/4), N=3..20", lvl_sum)

# (b) Lemma 9: every maximal minor of G obeys its transport bound, and the
#     minimum over ALL row sets is exactly floor(N^2/4)
for N in range(3, 7):
    G, rows, cols, nrm, _ = wc_build(N, True)
    tgt = (N * N) // 4
    viol, best, wb = 0, None, None
    for I in combinations(range(len(rows)), len(cols)):
        fb = wc_transport([rows[y] for y in I], cols)
        wb = fb if wb is None else min(wb, fb)
        o = wc_minor_ord(G, list(I), list(range(len(cols))))
        if o is None:
            continue
        viol += 1 if o < fb else 0
        best = o if best is None else min(best, o)
    check(f"N={N} every maximal minor of G >= its transport bound", viol == 0,
          f"violations {viol} over {math.comb(len(rows), len(cols))} minors")
    check(f"N={N} transport bound over all row sets >= floor(N^2/4) = {tgt}",
          wb >= tgt, f"min bound {wb}")
    check(f"N={N} measured min ord_J det G_I = {tgt}", best == tgt,
          f"measured {best}")

# (c) the theorem: ord_J det((X P_{O+} X)|_{V-}) = 2 floor(N^2/4)
for zz, lbl in ((True, "Heis"), (False, "XY  ")):
    devs = []
    for N in range(3, 11):
        G, rows, cols, nrm, _ = wc_build(N, zz)
        o = wc_gram_ord(G, nrm, list(range(len(cols))), list(range(len(cols))))
        if o != 2 * ((N * N) // 4):
            devs.append((N, o))
    check(f"{lbl} ord_J det((X P_O+ X)|_V-) = 2 floor(N^2/4), N=3..10",
          not devs, f"deviations {devs}")

# (d) the per-pair law: ord_J S_(c,c') = d_c + d_c' on the D- Schur complement
for N in range(3, 8):
    G, rows, cols, nrm, dcols = wc_build(N, True)
    ocols = [x for x in range(len(cols)) if x not in dcols]
    base = wc_gram_ord(G, nrm, ocols, ocols)
    bad = [(cols[c], cols[c2],
            wc_gram_ord(G, nrm, ocols + [c], ocols + [c2]) - base)
           for c in dcols for c2 in dcols
           if wc_gram_ord(G, nrm, ocols + [c], ocols + [c2]) - base
           != cols[c] + cols[c2]]
    check(f"N={N} T_OO is a unit at J=0 (ord 0)", base == 0, f"ord {base}")
    check(f"N={N} ord_J S_(c,c') = d_c + d_c' for all pairs", not bad,
          f"deviations {bad}")

# (f) Lemma 6 itself, entry by entry: (X P_{O+} X)|_{V-} = Y^T D Y against an
#     independent build of the left side straight in the cell basis; plus the
#     generality of the hypothesis (h real symmetric R-invariant tridiagonal):
#     a third family with NON-UNIFORM R-symmetric bonds and an arbitrary
#     R-symmetric diagonal must obey the same grading and the same valuation
def wc_direct_T(N, delta, z, h):
    """P_{V-} X P_{O+} X P_{V-} built directly in the cell basis (unnormalized
    V- columns), the independent left-hand side of Lemma 6."""
    k, dl = [[0] * (N * N) for _ in range(N * N)], [0] * (N * N)
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                k[c * N + b][r] += h[a][c]
                k[a * N + c][r] -= h[c][b]
            if a != b:
                dl[r] = delta[a] + delta[b]
    n2 = N * N
    X = [[Fraction(z) * k[i][j] for j in range(n2)] for i in range(n2)]
    for r in range(n2):
        X[r][r] -= 2 * dl[r]
    tq = [(N - 1 - r % N) * N + (N - 1 - r // N) for r in range(n2)]
    vmc, opc = [], []
    for r in range(n2):
        a, b, t = r // N, r % N, tq[r]
        if t != r and r < t:
            vmc.append((r, t))
        if a == b:
            continue
        opc.append((r,) if t == r else ((r, t) if r < t else None))
    opc = [o for o in opc if o]

    def proj(v):
        out = [Fraction(0)] * n2
        for sup in opc:
            c = sum(v[i] for i in sup)
            for i in sup:
                out[i] += Fraction(c, len(sup))
        return out

    T = []
    for r1, t1 in vmc:
        w = [Fraction(0)] * n2
        w[r1], w[t1] = Fraction(1), Fraction(-1)
        Xw = [sum(X[r][c] * w[c] for c in range(n2)) for r in range(n2)]
        PXw = proj(Xw)
        XPXw = [sum(X[r][c] * PXw[c] for c in range(n2)) for r in range(n2)]
        T.append([XPXw[r0] - XPXw[t0] for r0, t0 in vmc])
    return T


for N, hb, hd in ((4, [3, 5, 3], [2, -6, -6, 2]),
                  (5, [3, 5, 5, 3], [1, 4, 9, 4, 1]),
                  (6, [2, 7, 3, 7, 2], [5, -2, 8, 8, -2, 5])):
    hcus = [[0] * N for _ in range(N)]
    for a in range(N - 1):
        hcus[a][a + 1] = hcus[a + 1][a] = hb[a]
    for a in range(N):
        hcus[a][a] = hd[a]
    check(f"N={N} the third h is R-invariant (bonds and diagonal palindromic)",
          hb == hb[::-1] and hd == hd[::-1])
    for lbl, hh in (("Heisenberg", wc_se_h(N)), ("non-uniform bonds", hcus)):
        G_, rows_, cols_, nrm_, _ = wc_build(N, h=hh)
        zq = Fraction(3, 7)
        Td = wc_direct_T(N, wc_delta(N), zq, hh)
        n_ = len(cols_)
        rhs = [[sum(Fraction((G_[y][i][0] + zq * G_[y][i][1])
                             * (G_[y][j][0] + zq * G_[y][j][1]), nrm_[y])
                    for y in range(len(rows_))) for j in range(n_)]
               for i in range(n_)]
        dev = max(abs(Td[i][j] - rhs[i][j]) for i in range(n_) for j in range(n_))
        far_ = sum(1 for y in range(len(rows_)) for x in range(n_)
                   if abs(rows_[y] - cols_[x]) >= 2
                   and (G_[y][x][0] or G_[y][x][1]))
        o_ = wc_gram_ord(G_, nrm_, list(range(n_)), list(range(n_)))
        check(f"N={N} {lbl}: Lemma 6 identity exact, grading holds, "
              f"ord = 2 floor(N^2/4)",
              dev == 0 and far_ == 0 and o_ == 2 * ((N * N) // 4),
              f"dev {dev}, grading violations {far_}, ord {o_}")

# (g) the open half, reduced: the leading Schur matrix is a POSITIVE-weight
#     real Gram matrix of the vectors ghat_I(c) = [z^{d_c}] det Y_{I, O- + c},
#     so it is positive semidefinite and nonsingular exactly when those
#     floor(N/2) vectors are linearly independent
def wc_coeffs(vals, deg):
    m = deg + 1
    A = [[Fraction(i ** j) for j in range(m)] + [Fraction(vals[i])]
         for i in range(m)]
    for c in range(m):
        piv = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [v - f * w for v, w in zip(A[r], A[c])]
    return [A[i][m] for i in range(m)]


def wc_lead(G, nrm, ci, cj, want):
    n, nr = len(ci), len(nrm)
    vals = []
    for z in range(2 * n + 1):
        cI = [[G[y][x][0] + z * G[y][x][1] for y in range(nr)] for x in ci]
        cJ = [[G[y][x][0] + z * G[y][x][1] for y in range(nr)] for x in cj]
        vals.append(wc_det_frac(
            [[sum(Fraction(cI[i][y] * cJ[j][y], nrm[y]) for y in range(nr))
              for j in range(n)] for i in range(n)]))
    return wc_coeffs(vals, 2 * n)[want]


for N in (4, 5, 6):
    G, rows, cols, nrm, dcols = wc_build(N, True)
    ocols = [x for x in range(len(cols)) if x not in dcols]
    nR, nC = len(rows), len(ocols) + 1
    gh, wt = {c: {} for c in dcols}, {}
    for I in combinations(range(nR), nC):
        wt[I] = Fraction(1)
        for y in I:
            wt[I] /= nrm[y]
        for c in dcols:
            cs = ocols + [c]
            vals = [wc_det_int([[G[y][x][0] + z * G[y][x][1] for x in cs]
                                for y in I]) for z in range(nC + 1)]
            co = wc_coeffs(vals, nC)
            gh[c][I] = co[cols[c]] if cols[c] < len(co) else Fraction(0)
    Gram = [[sum(wt[I] * gh[c][I] * gh[c2][I] for I in wt) for c2 in dcols]
            for c in dcols]
    Sd = [[wc_lead(G, nrm, ocols + [c], ocols + [c2], cols[c] + cols[c2])
           for c2 in dcols] for c in dcols]
    base = wc_lead(G, nrm, ocols, ocols, 0)
    m = len(dcols)
    check(f"N={N} leading Schur matrix = positive-weight real Gram",
          all(Sd[i][j] == Gram[i][j] for i in range(m) for j in range(m))
          and base > 0, f"det T_OO(0) = {base}")
    S0 = [[Fraction(Sd[i][j], base) for j in range(m)] for i in range(m)]
    minors = [wc_det_frac([row[:kk + 1] for row in S0[:kk + 1]])
              for kk in range(m)]
    check(f"N={N} it is positive definite (all leading minors > 0)",
          all(mm > 0 for mm in minors), f"minors {[str(mm) for mm in minors]}")

# (e) what the order counts: at J = 0 the frozen root carries TWICE the
#     generic multiplicity (the anti-diagonal cells off the centre), so exactly
#     floor(N/2) modes depart as the coupling turns on
for N in range(3, 7):
    gl11 = r90_profile(N)
    K11, G11m = corner_pieces(N, gl11)
    gbar11 = sum(gl11) / N

    def blk(J, K=K11, G=G11m):
        return J * K - 2 * G

    m0, c0 = frozen_count_at(blk, -4 * gbar11, J_list=(0.0,))
    mJ, cJ = frozen_count_at(blk, -4 * gbar11)
    check(f"N={N} frozen root multiplicity at J=0 is 2 floor(N/2)",
          m0 == 2 * (N // 2), f"counts {c0} vs {cJ} at J != 0")
    check(f"N={N} exactly floor(N/2) modes depart", m0 - mJ == N // 2,
          f"{m0} -> {mJ}")

# ---------- G12: the exceptional couplings are defective ----------

print("G12 exceptional couplings: real, and a Jordan block sits on each")

# Exact throughout. At a root of the cofactor q(0)(J) the algebraic multiplicity
# is >= floor(N/2)+1 (q(0) is the coefficient of eps^floor(N/2), Section 6),
# while the pencil argument still gives only floor(N/2) geometric dimensions.
# A float rank test at a tuned degeneracy is worthless, so: N=3 runs over
# Q(sqrt(3)) (where J* = d1/sqrt(3) is irrational), and N=4 runs at a profile
# whose exceptional coupling is RATIONAL, so both multiplicities are computed
# in plain Gaussian rationals and the algebraic one comes from the
# characteristic polynomial itself, independently of the cofactor theorem.

class QSq:
    """a + b*sqrt(s), with a and b Gaussian rational (pairs of Fractions)."""
    __slots__ = ('a', 'b', 's')

    def __init__(self, a=(0, 0), b=(0, 0), s=1):
        self.a = (Fraction(a[0]), Fraction(a[1]))
        self.b = (Fraction(b[0]), Fraction(b[1]))
        self.s = s

    @staticmethod
    def _m(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def __add__(u, v):
        return QSq((u.a[0] + v.a[0], u.a[1] + v.a[1]),
                   (u.b[0] + v.b[0], u.b[1] + v.b[1]), u.s)

    def __sub__(u, v):
        return QSq((u.a[0] - v.a[0], u.a[1] - v.a[1]),
                   (u.b[0] - v.b[0], u.b[1] - v.b[1]), u.s)

    def __mul__(u, v):
        bb = QSq._m(u.b, v.b)
        aa = QSq._m(u.a, v.a)
        return QSq((aa[0] + u.s * bb[0], aa[1] + u.s * bb[1]),
                   tuple(x + y for x, y in zip(QSq._m(u.a, v.b),
                                               QSq._m(u.b, v.a))), u.s)

    def inv(u):
        nb = QSq._m(u.b, u.b)
        den = (u.a[0] * u.a[0] - u.a[1] * u.a[1] - u.s * nb[0],
               2 * u.a[0] * u.a[1] - u.s * nb[1])
        d = den[0] * den[0] + den[1] * den[1]
        ic = (den[0] / d, -den[1] / d)
        return QSq(QSq._m(u.a, ic), QSq._m((-u.b[0], -u.b[1]), ic), u.s)

    def is_zero(u):
        return u.a == (0, 0) and u.b == (0, 0)


def xc_build(N, gl, Jcoef, s, sqrt_J=True, zz=True):
    """Mtilde = L_block + 4 gbar over Q(sqrt(s), i), s a NON-SQUARE; zz=False
    drops the ZZ diagonal of h (the XY chain).

    The coupling is J = Jcoef*sqrt(s) when sqrt_J is True, and J = Jcoef (a plain
    rational, carried in the a-slot) when it is False. s must not be a perfect
    square: in a + b*sqrt(1) the element a = b has zero norm, the ring is not a
    field, and the elimination below would divide by zero.
    """
    assert s > 0 and round(s ** 0.5) ** 2 != s, "s must be a positive non-square"
    h = se_h_frac(N)
    if not zz:
        h = [[h[a][b] if a != b else Fraction(0) for b in range(N)]
             for a in range(N)]
    gbar = sum(gl) / N
    n2 = N * N
    M = [[QSq(s=s) for _ in range(n2)] for _ in range(n2)]

    def add_i(r, c, coeff, in_a):                 # add J*(-i) to the entry
        cur = M[r][c]
        if in_a:
            M[r][c] = QSq((cur.a[0], cur.a[1] - coeff), cur.b, s)
        else:
            M[r][c] = QSq(cur.a, (cur.b[0], cur.b[1] - coeff), s)

    in_a = not sqrt_J
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c]:
                    add_i(r, c * N + b, Jcoef * h[a][c], in_a)
                if h[c][b]:
                    add_i(r, a * N + c, -Jcoef * h[c][b], in_a)
            diag = 4 * gbar - (2 * (gl[a] + gl[b]) if a != b else 0)
            cur = M[r][r]
            M[r][r] = QSq((cur.a[0] + diag, cur.a[1]), cur.b, s)
    return M


def xc_matmul(A, B, s):
    n = len(A)
    C = [[QSq(s=s) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k].is_zero():
                continue
            a = A[i][k]
            for j in range(n):
                C[i][j] = C[i][j] + a * B[k][j]
    return C


def xc_null(M):
    n = len(M)
    M = [row[:] for row in M]
    rank = 0
    for c in range(n):
        piv = next((i for i in range(rank, n) if not M[i][c].is_zero()), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = M[rank][c].inv()
        for i in range(rank + 1, n):
            if M[i][c].is_zero():
                continue
            f = M[i][c] * inv
            for j in range(c, n):
                M[i][j] = M[i][j] - f * M[rank][j]
        rank += 1
        if rank == n:
            break
    return n - rank


def xc_jordan(N, gl, Jcoef, s, sqrt_J=True):
    """(nullity Mt, nullity Mt^2, nullity Mt^3): geometric, then the algebraic
    multiplicity once it stabilises, with the increments giving the block sizes.

    The plateau is what licenses reading the last entry as the algebraic
    multiplicity: once two consecutive kernel dimensions agree they agree
    forever, so no deeper block can hide. This is asserted here rather than
    left to the caller, so the routine cannot silently under-report a block of
    size 3 or more if it is reused at a larger N."""
    M = xc_build(N, gl, Jcoef, s, sqrt_J)
    M2 = xc_matmul(M, M, s)
    M3 = xc_matmul(M2, M, s)
    n1, n2, n3 = xc_null(M), xc_null(M2), xc_null(M3)
    assert n2 == n3, f"kernel chain has not stabilised by power 3: {n1, n2, n3}"
    return n1, n2, n3


def xc_chain(N, gl, Jcoef, s, sqrt_J=True, zz=True, kmax=5):
    """Nullities of Mtilde^k for k = 1, 2, ... up to the first plateau (the
    plateau entry included), for chains that may need more than three powers.
    Raises if no plateau is reached by kmax, so a deeper block cannot hide."""
    M = xc_build(N, gl, Jcoef, s, sqrt_J, zz)
    P, out = M, [xc_null(M)]
    for _ in range(kmax - 1):
        P = xc_matmul(P, M, s)
        out.append(xc_null(P))
        if out[-1] == out[-2]:
            return tuple(out)
    raise AssertionError(f"kernel chain has not stabilised by power {kmax}: {out}")


def xc_nullity(N, gl, Jcoef, s, sqrt_J=True):
    return xc_null(xc_build(N, gl, Jcoef, s, sqrt_J))


def xc_charpoly(N, gl, J, zz=True):
    """Coefficients (re, im), lowest first, of det(eps I - Mtilde), rational J;
    zz=False drops the ZZ diagonal of h (the XY chain)."""
    h = se_h_frac(N)
    if not zz:
        h = [[h[a][b] if a != b else Fraction(0) for b in range(N)]
             for a in range(N)]
    gbar = sum(gl) / N
    n2 = N * N
    base = [[GQ(0) for _ in range(n2)] for _ in range(n2)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                base[r][c * N + b] += GQ(0, -J * h[a][c])
                base[r][a * N + c] += GQ(0, J * h[c][b])
            if a != b:
                base[r][r] += GQ(-2 * (gl[a] + gl[b]))
            base[r][r] += GQ(4 * gbar)
    nodes = [Fraction(k + 1, 7) for k in range(n2 + 1)]
    vals = []
    for e in nodes:
        A = [[(GQ(e) - base[i][j]) if i == j else GQ(0) - base[i][j]
              for j in range(n2)] for i in range(n2)]
        vals.append(det_exact(A))
    m = len(nodes)

    def solve(comp):
        A = [[Fraction(nodes[i] ** j) for j in range(m)] + [comp[i]]
             for i in range(m)]
        for c in range(m):
            piv = next(r for r in range(c, m) if A[r][c] != 0)
            A[c], A[piv] = A[piv], A[c]
            inv = 1 / A[c][c]
            A[c] = [v * inv for v in A[c]]
            for r in range(m):
                if r != c and A[r][c] != 0:
                    f = A[r][c]
                    A[r] = [v - f * w for v, w in zip(A[r], A[c])]
        return [A[i][m] for i in range(m)]

    return solve([v.a for v in vals]), solve([v.b for v in vals])


def xc_alg_mult(N, gl, J):
    """Order of vanishing of det(eps I - Mtilde) at eps = 0, rational J."""
    re, im = xc_charpoly(N, gl, J)
    return next(i for i in range(len(re)) if re[i] != 0 or im[i] != 0)


# (a) N=3 over Q(sqrt(3)): at the closed-form exceptional coupling J* = d1/sqrt(3)
#     the kernel dimensions of the powers give the whole Jordan signature, with
#     no appeal to the cofactor theorem: 1, 2, 2 means geometric 1, algebraic 2,
#     one block of size exactly 2.
gb3 = Fraction(9, 100)
for d1 in (Fraction(1, 50), Fraction(1, 20), Fraction(7, 100)):
    gl3 = [gb3 + d1, gb3, gb3 - d1]
    sig = xc_jordan(3, gl3, d1 / 3, 3)          # J* = (d1/3)*sqrt(3)
    check(f"N=3 d1={d1}: at J* the nullities are (1, 2, 2), one 2x2 block",
          sig == (1, 2, 2), f"nullities {sig}")
sig_ctrl = xc_jordan(3, [gb3 + Fraction(1, 50), gb3, gb3 - Fraction(1, 50)],
                     Fraction(1, 7), 3)
check("N=3 control at a non-exceptional coupling: (1, 1, 1), semisimple",
      sig_ctrl == (1, 1, 1), f"nullities {sig_ctrl}")

# (b) N=4 at a profile whose exceptional coupling is RATIONAL: the same signature
#     by the same route, and the algebraic multiplicity confirmed a second time
#     from the characteristic polynomial itself; two neighbouring couplings as
#     controls
sc = Fraction(1, 1000)
gl4 = [Fraction(9, 100) + 1 * sc, Fraction(9, 100) + 3 * sc,
       Fraction(9, 100) - 3 * sc, Fraction(9, 100) - 1 * sc]
sig4 = xc_jordan(4, gl4, Fraction(1, 1000), 2, sqrt_J=False)
alg = xc_alg_mult(4, gl4, Fraction(1, 1000))
check("N=4 at the rational J* = 1/1000: nullities (2, 3, 3), one 2x2 block "
      "beside one 1x1", sig4 == (2, 3, 3), f"nullities {sig4}")
check("N=4 the algebraic multiplicity 3 again from the characteristic "
      "polynomial (two independent routes agree)", alg == sig4[-1],
      f"charpoly {alg}, powers {sig4[-1]}")
for Jc in (Fraction(1, 999), Fraction(1, 1001)):
    s4, a2 = xc_jordan(4, gl4, Jc, 2, sqrt_J=False), xc_alg_mult(4, gl4, Jc)
    check(f"N=4 control J = {Jc}: (2, 2, 2) and charpoly 2, semisimple",
          s4 == (2, 2, 2) and a2 == 2, f"nullities {s4}, charpoly {a2}")

# (c) the taxed stratum reaches a block of size three. Where the cofactor and the
#     next coefficient of the characteristic polynomial vanish at one coupling,
#     two eigenvalues arrive together, the algebraic count rises by two and the
#     geometric one stays floor(N/2). On the XY chain the next coefficient carries
#     the whole factor of q(0), so that is every exceptional coupling; on the
#     Heisenberg chain it needs a second coincidence. Every rate here is >= 0.
Fr = Fraction


def sym_corner(N, gl, J, zz=True):
    h = se_h_frac(N)
    M = sp.zeros(N * N, N * N)
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c] and (zz or a != c):
                    M[r, c * N + b] += -sp.I * J * sp.Rational(h[a][c])
                if h[c][b] and (zz or c != b):
                    M[r, a * N + c] += sp.I * J * sp.Rational(h[c][b])
            if a != b:
                M[r, r] += -2 * (gl[a] + gl[b])
            M[r, r] += 4 * sum(gl) / N
    return M


Js, es, ds, gs = sp.symbols('J eps d g')
for zz, name, fac in ((False, "XY", 2), (True, "Heisenberg", 3)):
    cf = sym_corner(3, [gs + ds, gs, gs - ds], Js, zz).charpoly(es).all_coeffs()[::-1]
    c1, c2 = sp.expand(cf[1]), sp.expand(cf[2])
    F = ds ** 2 - fac * Js ** 2
    g12 = sp.factor(sp.gcd(c1, c2))
    if zz:
        ok = sp.simplify(g12 / gs).is_number
    else:
        ok = sp.rem(sp.Poly(c2, Js, ds, gs), sp.Poly(F, Js, ds, gs)).is_zero
    check(f"N=3 {name}: the eps^2 coefficient " +
          ("shares only a monomial with q(0)" if zz else
           "carries q(0)'s whole factor d^2 - 2J^2"), ok and
          sp.rem(sp.Poly(c1, Js, ds, gs), sp.Poly(F, Js, ds, gs)).is_zero,
          f"gcd {g12}")
sig = xc_chain(3, [Fr(1, 2), Fr(1), Fr(3, 2)], Fr(1, 4), 2, zz=False)
check("N=3 XY (1/2,1,3/2) at J* = 1/(2 sqrt 2): (1, 2, 3, 3), a 3x3 at N = 3",
      sig == (1, 2, 3, 3), f"nullities {sig}")
sig = xc_chain(3, [Fr(1, 2), Fr(1), Fr(3, 2)], Fr(1, 6), 3)
check("N=3 Heisenberg, same profile, at its J* = 1/(2 sqrt 3): (1, 2, 2)",
      sig == (1, 2, 2), f"nullities {sig}")
# Heisenberg N = 3: at the exceptional coupling 3J^2 = d^2 the eps^2 coefficient
# reduces to -(1024/9) g d^4 (12 g^2 - d^2), so the second coincidence needs
# |d| = 2 sqrt(3) g, beyond the non-negative rates (|d| <= g). Checked there.
cfH = sym_corner(3, [gs + ds, gs, gs - ds], Js, True).charpoly(es).all_coeffs()[::-1]
remH = sp.rem(sp.Poly(sp.expand(cfH[2]), Js), sp.Poly(3 * Js ** 2 - ds ** 2, Js))
ratio = sp.simplify(remH.as_expr() / (gs * ds ** 4 * (12 * gs ** 2 - ds ** 2)))
check("N=3 Heisenberg: eps^2 coefficient at 3J^2 = d^2 is "
      "-(1024/9) g d^4 (12 g^2 - d^2)", ratio == sp.Rational(-1024, 9),
      f"ratio {ratio}")


def sym_nullities(M, kmax=5):
    n, P, out = M.shape[0], M, []
    for _ in range(kmax):
        out.append(n - P.rank(simplify=True))
        if len(out) > 1 and out[-1] == out[-2]:
            return tuple(out)
        P = P * M
    raise AssertionError(f"no plateau by power {kmax}: {out}")


gain = [1 + 2 * sp.sqrt(3), sp.Integer(1), 1 - 2 * sp.sqrt(3)]
sig = sym_nullities(sym_corner(3, gain, sp.Integer(2), True))
check("N=3 Heisenberg (1+2sqrt3, 1, 1-2sqrt3) at J* = 2: (1, 2, 3, 3), a 3x3 "
      "with a negative rate", sig == (1, 2, 3, 3), f"nullities {sig}")
sig = sym_nullities(sym_corner(3, gain, sp.Integer(3), True))
check("N=3 Heisenberg, same profile, control J = 3: (1, 1)", sig == (1, 1),
      f"nullities {sig}")
x4 = [Fr(1), Fr(3, 2), Fr(1, 2), Fr(1)]
sig = xc_chain(4, x4, Fr(1, 2), 2, sqrt_J=False, zz=False)
check("N=4 XY (1,3/2,1/2,1), not a transversal, at J* = 1/2: (2, 3, 4, 4)",
      sig == (2, 3, 4, 4), f"nullities {sig}")
sig = xc_chain(4, x4, Fr(1, 3), 2, sqrt_J=False, zz=False)
check("N=4 XY (1,3/2,1/2,1) control J = 1/3: (2, 2)", sig == (2, 2),
      f"nullities {sig}")
# N = 4 symbolically, on delta = (d1, d2, -d2, -d1): the characteristic polynomial
# over Q[z, g, d1, d2] with J = i z (every entry of Mtilde is then real).
from sympy.polys.matrices import DomainMatrix  # noqa: E402
zs, d1s, d2s = sp.symbols('z d1 d2')


def dm_coeffs(N, gl, zz):
    h = se_h_frac(N)
    rows = [[sp.Integer(0)] * (N * N) for _ in range(N * N)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c] and (zz or a != c):
                    rows[r][c * N + b] += zs * sp.Rational(h[a][c])
                if h[c][b] and (zz or c != b):
                    rows[r][a * N + c] -= zs * sp.Rational(h[c][b])
            if a != b:
                rows[r][r] += -2 * (gl[a] + gl[b])
            rows[r][r] += 4 * sum(gl) / N
    dm = DomainMatrix.from_list_sympy(N * N, N * N, rows)
    cp = [dm.domain.to_sympy(c) for c in dm.charpoly()][::-1]
    return [sp.expand(c.subs(zs, -sp.I * Js)) for c in cp]


gl4s = [gs + d1s, gs + d2s, gs - d2s, gs - d1s]
cX = dm_coeffs(4, gl4s, False)
FX = (5 * Js ** 4 - 2 * Js ** 2 * d1s ** 2 - 8 * Js ** 2 * d1s * d2s
      - 6 * Js ** 2 * d2s ** 2 + (d1s ** 2 - d2s ** 2) ** 2)
GX = (6 * Js ** 6 - 2 * Js ** 4 * (d1s - d2s) ** 2 + gs ** 2 * (
    5 * Js ** 4 - 2 * Js ** 2 * (d1s + d2s) ** 2 + (d1s ** 2 - d2s ** 2) ** 2))
check("N=4 XY, symbolic: eps^2 = 2^20 g^2 J^8 F and eps^3 = -2^18 J^2 g F G, so "
      "every root of q(0) is a root of the next coefficient",
      sp.expand(cX[2] - 2 ** 20 * gs ** 2 * Js ** 8 * FX) == 0
      and sp.expand(cX[3] + 2 ** 18 * Js ** 2 * gs * FX * GX) == 0)
cH = dm_coeffs(4, gl4s, True)
gH = sp.factor(sp.gcd(cH[2], cH[3]))
check("N=4 Heisenberg, symbolic: the eps^2 and eps^3 coefficients share only a "
      "monomial", sp.Poly(gH, Js, gs, d1s, d2s).is_monomial, f"gcd {gH}")
cHs = [sp.expand(c.subs({d1s: -1, d2s: 1})) for c in cH[2:4]]
check("N=4 Heisenberg offsets (-1,1,-1,1), symbolic: eps^2 = 2^23 g^2 J^10 "
      "(J^2 - 1), eps^3 = -2^21 g J^6 (5J^6 + 8g^2J^4 - 7J^4 - 8g^2J^2 + 2g^2)",
      sp.expand(cHs[0] - 2 ** 23 * gs ** 2 * Js ** 10 * (Js ** 2 - 1)) == 0
      and sp.expand(cHs[1] + 2 ** 21 * gs * Js ** 6 * (
          5 * Js ** 6 + 8 * gs ** 2 * Js ** 4 - 7 * Js ** 4
          - 8 * gs ** 2 * Js ** 2 + 2 * gs ** 2)) == 0)
t4 = [Fr(0), Fr(2), Fr(0), Fr(2)]
sig = xc_chain(4, t4, Fr(1), 2, sqrt_J=False)
alg = xc_alg_mult(4, t4, Fr(1))
check("N=4 Heisenberg (0,2,0,2) at J* = 1: nullities (2, 3, 4, 4), one 3x3 "
      "block beside one 1x1", sig == (2, 3, 4, 4), f"nullities {sig}")
check("N=4 Heisenberg (0,2,0,2): the algebraic multiplicity 4 again from the "
      "characteristic polynomial", alg == sig[-1],
      f"charpoly {alg}, powers {sig[-1]}")
for Jc in (Fr(1, 2), Fr(2)):
    sc_ = xc_chain(4, t4, Jc, 2, sqrt_J=False)
    check(f"N=4 Heisenberg (0,2,0,2) control J = {Jc}: (2, 2), semisimple",
          sc_ == (2, 2), f"nullities {sc_}")
sig = xc_chain(4, [Fr(1), Fr(3), Fr(1), Fr(3)], Fr(1), 2, sqrt_J=False)
alg = xc_alg_mult(4, [Fr(1), Fr(3), Fr(1), Fr(3)], Fr(1))
check("N=4 Heisenberg, the same offsets at gbar = 2, (1,3,1,3), J* = 1: "
      "(2, 3, 3), a 2x2 again, charpoly 3", sig == (2, 3, 3) and alg == 3,
      f"nullities {sig}, charpoly {alg}")
t4b = [Fr(2), Fr(2), Fr(0), Fr(0)]
sig = xc_chain(4, t4b, Fr(1), 3)                 # J* = sqrt(3)
check("N=4 Heisenberg, the other transversal (2,2,0,0) at J* = sqrt(3): "
      "(2, 3, 3), a 2x2", sig == (2, 3, 3), f"nullities {sig}")
sig = xc_chain(4, t4b, Fr(4, 5), 5, zz=False)    # J* = 4/sqrt(5)
check("N=4 XY (2,2,0,0) at J* = 4/sqrt(5): (2, 3, 4, 4), the same pair on XY",
      sig == (2, 3, 4, 4), f"nullities {sig}")
sig = xc_chain(5, [Fr(1), Fr(0), Fr(1), Fr(2), Fr(1)], Fr(1), 2, sqrt_J=False)
check("N=5 Heisenberg (1,0,1,2,1) at J* = 1: (2, 3, 3), a 2x2 at N = 5",
      sig == (2, 3, 3), f"nullities {sig}")

# (d) the counting question of Section 12, exactly: the cofactor is even in
#     z = -i J, so put w = z^2 and strip the J-monomial; a real coupling means
#     w < 0, and Sturm's theorem counts those exactly. The point of the check is
#     the NEGATIVE result: the count is not a function of N, since two generic
#     profiles on the same N = 6 locus disagree.

def st_trim(p):
    while len(p) > 1 and p[-1] == 0:
        p = p[:-1]
    return p


def st_rem(a, b):
    a = a[:]
    while len(a) >= len(b) and any(x != 0 for x in a):
        d, c = len(a) - len(b), a[-1] / b[-1]
        for i in range(len(b)):
            a[d + i] -= c * b[i]
        a = st_trim(a)
        if len(a) < len(b):
            break
    return st_trim(a)


def st_chain(p):
    p = st_trim(p)
    chain = [p, st_trim([p[i] * i for i in range(1, len(p))])]
    while len(chain[-1]) > 1:
        r = st_rem(chain[-2], chain[-1])
        if all(x == 0 for x in r):
            break
        chain.append([-x for x in r])
    return chain


def st_var(chain, at_minus_inf, x=None):
    sg = []
    for p in chain:
        v = (p[-1] * (-1) ** (len(p) - 1) if at_minus_inf
             else sum(c * (x ** i) for i, c in enumerate(p)))
        if v != 0:
            sg.append(1 if v > 0 else -1)
    return sum(1 for i in range(len(sg) - 1) if sg[i] * sg[i + 1] < 0)


def st_real_pairs(N, delta):
    """Distinct real +- pairs of nonzero exceptional couplings, exact."""
    Y, rows, cols, nrm, _ = wc_build(N, True, delta=delta)
    n = len(cols)
    vals = []
    for z in range(2 * n + 1):
        col = [[Y[y][x][0] + z * Y[y][x][1] for y in range(len(rows))]
               for x in range(n)]
        vals.append(wc_det_frac(
            [[sum(Fraction(col[i][y] * col[j][y], nrm[y])
                  for y in range(len(rows))) for j in range(n)]
             for i in range(n)]))
    c = wc_coeffs(vals, 2 * n)
    assert all(c[i] == 0 for i in range(1, len(c), 2)), "cofactor not even in z"
    w = st_trim([c[2 * k] for k in range(len(c) // 2 + 1)])
    m = min(i for i, x in enumerate(w) if x != 0)          # strip the monomial
    ch = st_chain(w[m:])
    return st_var(ch, True) - st_var(ch, False, Fraction(0)), len(w[m:]) - 1


print("G13 the counting question: real exceptional couplings, exact Sturm")
for N, half, want in ((3, [2], 1), (3, [5], 1), (4, [2, -3], 2),
                      (5, [2, 3], 2), (6, [2, -3, 5], 2), (6, [1, 2, 3], 4)):
    delta = [0] * N
    for i, v in enumerate(half[:N // 2]):
        delta[i], delta[N - 1 - i] = v, -v
    pairs, deg = st_real_pairs(N, delta)
    check(f"N={N} delta-half={half}: {want} real pair(s) of {deg} candidates",
          pairs == want, f"counted {pairs}, w-degree {deg}")
check("the count is NOT a function of N: two generic N=6 profiles disagree",
      st_real_pairs(6, [2, -3, 5, -5, 3, -2])[0]
      != st_real_pairs(6, [1, 2, 3, -3, -2, -1])[0])

# ---------- G14: the pointed grading and sharpness (proof doc Section 8.1) ----

print("G14 pointed grading chi_x: admissibility, the census, the staircase")


def pg_chi(N, x, a, b):
    return abs(a - x) + abs(b - (N + 1 - x))


def pg_sets(N):
    """(rows, columns, anti-diagonal rows, diagonal columns) as index lists."""
    _, rows, cols, _, dcols = wc_build(N, True)
    vm, op = [], []
    n2 = N * N
    tq = [(N - 1 - r % N) * N + (N - 1 - r // N) for r in range(n2)]
    for r in range(n2):
        a, b, t = r // N, r % N, tq[r]
        if t != r and r < t:
            vm.append((r, t))
        if a == b:
            continue
        if t == r:
            op.append((r,))
        elif r < t:
            op.append((r, t))
    anti = [y for y in range(len(op)) if len(op[y]) == 1]
    return vm, op, anti, dcols, rows, cols


for N in range(3, 10):
    vm, op, anti, dcols, rows, cols = pg_sets(N)
    ocols = [i for i in range(len(vm)) if i not in dcols]
    bad_adm, bad_F, bad_h = 0, 0, 0
    for y in anti:
        x = op[y][0] // N + 1
        keep = [yy for yy in range(len(op)) if yy not in anti or yy == y]
        # admissibility has TWO halves (Lemma 7); test both, not just the first
        # (a) tauQ-invariance: constant on every parity basis vector
        for cells in op + [v for v in vm]:
            vals = {pg_chi(N, x, r // N + 1, r % N + 1) for r in cells}
            bad_adm += 0 if len(vals) == 1 else 1
        # (b) one hop moves chi_x by at most one
        for a in range(1, N + 1):
            for b in range(1, N + 1):
                base = pg_chi(N, x, a, b)
                for a2, b2 in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1)):
                    if 1 <= a2 <= N and 1 <= b2 <= N:
                        bad_adm += (0 if abs(pg_chi(N, x, a2, b2) - base) <= 1
                                    else 1)
        for c in dcols:
            site = vm[c][0] // N + 1
            h = pg_chi(N, x, site, site)
            bad_h += 0 if h == max(abs(N + 1 - 2 * site),
                                   abs(N + 1 - 2 * x)) else 1
            A = ocols + [c]
            pc = [pg_chi(N, x, vm[i][0] // N + 1, vm[i][0] % N + 1) for i in A]
            pr = [pg_chi(N, x, op[i][0] // N + 1, op[i][0] % N + 1)
                  for i in keep]
            for j in range(1, h + 3):
                F = sum(1 for v in pc if v >= j) - sum(1 for v in pr if v >= j)
                bad_F += 0 if F == (1 if h >= j else 0) else 1
    check(f"N={N} chi_x is admissible: tauQ-invariant AND one-hop Lipschitz",
          bad_adm == 0, f"violations {bad_adm}")
    check(f"N={N} chi_x(c,c) = max(d_c, d_x), the L1 walk length", bad_h == 0,
          f"violations {bad_h}")
    check(f"N={N} the census collapses: F_j = [chi_x(c,c) >= j]", bad_F == 0,
          f"violations {bad_F}")

# the case split of Lemma 10's proof, exhaustively. It stood inverted in the
# document once (a review catch), so it is pinned here: chi_x(c,c) is d_c when
# x lies between c and R(c), and d_x otherwise, and both readings agree with
# max(d_c, d_x).
split_bad = []
for N in range(3, 13):
    for c in range(1, N + 1):
        for x in range(1, N + 1):
            if x == N + 1 - x:
                continue
            chi = abs(c - x) + abs(c - (N + 1 - x))
            dc, dx = abs(N + 1 - 2 * c), abs(N + 1 - 2 * x)
            between = min(c, N + 1 - c) <= x <= max(c, N + 1 - c)
            if chi != (dc if between else dx) or chi != max(dc, dx):
                split_bad.append((N, c, x))
check("Lemma 10 case split: chi_x(c,c) = d_c iff x lies between c and R(c), "
      "N = 3..12", not split_bad, f"deviations {split_bad[:5]}")

# the order law itself, and the staircase it produces, exactly (N = 4..7)
for N in range(4, 8):
    delta = wc_delta(N)
    Y, rows, cols, nrm, dcols = wc_build(N, True)
    vm, op, anti, _, _, _ = pg_sets(N)
    ocols = [i for i in range(len(cols)) if i not in dcols]
    bad_ord, staircase = [], {}
    for y in anti:
        x = op[y][0] // N + 1
        dx = abs(N + 1 - 2 * x)
        keep = [yy for yy in range(len(op)) if yy not in anti or yy == y]
        for c in dcols:
            site = vm[c][0] // N + 1
            dc = abs(N + 1 - 2 * site)
            o = wc_minor_ord(Y, keep, ocols + [c])
            if o != max(dc, dx):
                bad_ord.append((x, site, o, max(dc, dx)))
            staircase.setdefault(dc, set())
            if o == dc:
                staircase[dc].add(x)
    check(f"N={N} ord det Y_(I_x, A_c) = max(d_c, d_x) for every pair and cell",
          not bad_ord, f"deviations {bad_ord}")
    ds = sorted(staircase)
    nested = all(staircase[ds[i]] < staircase[ds[i + 1]]
                 for i in range(len(ds) - 1))
    intervals = all(staircase[d] == {x for x in
                                     [op[y][0] // N + 1 for y in anti]
                                     if abs(N + 1 - 2 * x) <= d}
                    for d in ds)
    check(f"N={N} the supports are the intervals between each pair's own sites",
          intervals, f"supports {[sorted(staircase[d]) for d in ds]}")
    check(f"N={N} and they are STRICTLY nested, so the matrix is triangular",
          nested, f"sizes {[len(staircase[d]) for d in ds]}")

# ---------- G15: the bound is an index (proof doc Section 3.1) ----------

print("G15 the index reading: the mirror's trace, and the physics taken away")

# (a) the surplus IS the trace: for an involution permuting a basis, dim(+) - dim(-) equals the
#     number of fixed basis vectors. Here that is the anti-diagonal, one cell per site.
for N in range(3, 11):
    n2 = N * N
    TQ = np.zeros((n2, n2))
    for a in range(N):
        for b in range(N):
            TQ[(N - 1 - b) * N + (N - 1 - a), a * N + b] = 1.0
    w = np.linalg.eigvalsh(TQ)
    dp, dm = int(np.sum(w > 0)), int(np.sum(w < 0))
    fixed = sum(1 for a in range(N) for b in range(N)
                if (N - 1 - b) * N + (N - 1 - a) == a * N + b)
    check(f"N={N} trace(tauQ) = fixed cells = dim(+) - dim(-) = N",
          int(round(np.trace(TQ))) == fixed == dp - dm == N,
          f"trace {int(round(np.trace(TQ)))}, fixed {fixed}, dim(+)-dim(-) {dp - dm}")

# (b) take the physics away. A RANDOM tauQ-odd matrix -- no Hamiltonian, no chain, no rates -- keeps
#     the whole effect. Three regimes, and the third is the control that shows oddness is everything:
#       odd, no even defect      -> kernel N              (the full fixed-cell count)
#       odd, with the defect     -> kernel floor(N/2)     (the theorem's count)
#       NOT odd, with the defect -> kernel 0              (no hypothesis, no freezing)
rng15 = np.random.default_rng(20260725)
for N in range(3, 9):
    n2 = N * N
    TQ = np.zeros((n2, n2))
    for a in range(N):
        for b in range(N):
            TQ[(N - 1 - b) * N + (N - 1 - a), a * N + b] = 1.0
    Dg = np.diag([1.0 if r // N == r % N else 0.0 for r in range(n2)])
    bare, taxed, generic = [], [], []
    for _ in range(6):
        A = rng15.normal(size=(n2, n2))
        X = (A - TQ @ A @ TQ) / 2                       # the tauQ-ODD part of pure noise
        kappa = 3.0 + rng15.normal()

        def nullity(M):
            s = np.linalg.svd(M, compute_uv=False)
            return int(np.sum(s < 1e-9 * max(1.0, s[0])))

        bare.append(nullity(X - Dg @ X @ Dg))
        taxed.append(nullity(X - Dg @ X @ Dg + kappa * Dg))
        generic.append(nullity(A - Dg @ A @ Dg + kappa * Dg))
    check(f"N={N} odd noise alone freezes N = {N} directions",
          set(bare) == {N}, f"kernels {sorted(set(bare))}")
    check(f"N={N} with the even defect it freezes floor(N/2) = {N // 2}",
          set(taxed) == {N // 2}, f"kernels {sorted(set(taxed))}")
    check(f"N={N} a NOT-odd operator freezes nothing", set(generic) == {0},
          f"kernels {sorted(set(generic))}")

# ---------- G16: the zero-mean stratum (proof doc Sections 5, 6, 9, 12) ----------

print("G16 gbar = 0: the tax is not charged, the count is N, the census opens")

# G15(b) took the physics away and found that odd noise WITHOUT the even defect freezes
# N directions rather than floor(N/2). That regime is reachable inside the theorem's own
# hypotheses: Section 1 never asks the rates to be positive, so gbar = 0 is a profile on
# the locus, and there 4*gbar*P_D is the zero matrix. This group runs it.
#
# Ranks are exact over GF(p) with r standing for a square root of -1 (integer profiles,
# integer J, so every entry lies in Z[i]). A float rank is the least trustworthy
# measurement available here, since the departing modes sit at spacing J^(2d) from the
# root; and rank mod p can only fall below the rank over Q, so a nullity measured this
# way can only overstate the multiplicity, which is why (a) runs two primes.

P16 = (10 ** 9 + 9, 998244353)      # both = 1 (mod 4), so -1 is a square mod p


def _sqrt_m1(p):
    for a in range(2, 500):
        r = pow(a, (p - 1) // 4, p)
        if (r * r) % p == p - 1:
            return r
    raise RuntimeError(f"no square root of -1 mod {p}")


def _r90_profile_int(N, tg):
    """r90_profile scaled by 100, in integers. Pair with J scaled by 100 as well:
    scaling rates and coupling together scales L, which moves no rank."""
    half = [4, 6, 7][:N // 2]
    return half + ([tg // 2] if N % 2 else []) + [tg - g for g in reversed(half)]


def _block_modp(N, gl, J, pq, pmod, r, Hbuild=build_H):
    """general_block(), but over GF(pmod) with r for i. gl and J integers."""
    d = 2 ** N
    H = Hbuild(N)
    pp, qq = pq
    cells = [(i, j) for i in range(d) for j in range(d)
             if bin(i).count('1') == pp and bin(j).count('1') == qq]
    idx = {c: k for k, c in enumerate(cells)}
    n = len(cells)
    M = [[0] * n for _ in range(n)]
    for a2, (i, j) in enumerate(cells):
        for k in range(d):
            hik = int(round(H[i, k])) * J
            if hik and (k, j) in idx:
                c2 = idx[(k, j)]
                M[a2][c2] = (M[a2][c2] - r * hik) % pmod
            hkj = int(round(H[k, j])) * J
            if hkj and (i, k) in idx:
                c2 = idx[(i, k)]
                M[a2][c2] = (M[a2][c2] + r * hkj) % pmod
        t = i ^ j
        M[a2][a2] = (M[a2][a2]
                     - 2 * sum(gl[m] for m in range(N) if (t >> (N - 1 - m)) & 1)) % pmod
    return M, n


def _rank_modp(M, pmod):
    M = [row[:] for row in M]
    n = len(M)
    if n == 0:
        return 0
    rank = 0
    for col in range(len(M[0])):
        piv = next((rr for rr in range(rank, n) if M[rr][col]), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col], pmod - 2, pmod)
        M[rank] = [(v * inv) % pmod for v in M[rank]]
        for rr in range(n):
            if rr != rank and M[rr][col]:
                f = M[rr][col]
                M[rr] = [(x - f * y) % pmod for x, y in zip(M[rr], M[rank])]
        rank += 1
        if rank == n:
            break
    return rank


def _matmul_modp(A, B, pmod):
    Bt = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) % pmod for col in Bt] for row in A]


def _rank_modp_np(M, pmod):
    """Same elimination over GF(pmod), vectorised. Exact: every entry stays an int64
    residue and the pivot inverse is a modular inverse, so this is the pure-Python
    routine's answer, not an approximation of it. Needed for the census at N = 6,
    where the middle block is 400 x 400 and row-at-a-time Python is minutes."""
    A = np.asarray(M, dtype=np.int64) % pmod
    n, m = A.shape
    rk = 0
    for col in range(m):
        nz = np.nonzero(A[rk:, col])[0]
        if nz.size == 0:
            continue
        pr = rk + int(nz[0])
        if pr != rk:
            A[[rk, pr]] = A[[pr, rk]]
        A[rk] = (A[rk] * pow(int(A[rk, col]), pmod - 2, pmod)) % pmod
        hit = np.nonzero(A[:, col])[0]
        hit = hit[hit != rk]
        if hit.size:
            A[hit] = (A[hit] - np.outer(A[hit, col], A[rk])) % pmod
        rk += 1
        if rk == n:
            break
    return rk


# the integer profile is the committed one, scaled: keeps G16 on the same locus as G1-G14
for N in range(3, 8):
    for tg in (18, 0):
        check(f"N={N} integer profile at tg={tg} matches r90_profile scaled by 100",
              _r90_profile_int(N, tg) == [round(100 * g) for g in r90_profile(N, tg / 100)],
              f"{_r90_profile_int(N, tg)} vs {[round(100 * g) for g in r90_profile(N, tg / 100)]}")

# (a) the corner block: floor(N/2) at gbar != 0, exactly N at gbar = 0, both chains,
#     and SEMISIMPLE in both cases (the nullity of M~^k does not grow with k).
for Hb, cname in ((build_H, "Heisenberg"), (build_H_xy, "XY")):
    for N in range(3, 8):
        for tg, want in ((18, N // 2), (0, N)):
            gl = _r90_profile_int(N, tg)
            gbar2 = 2 * sum(gl) // N          # 2*gbar in the integer scale; = tg
            ok = True
            seen = []
            for J in (100, 230):
                for pmod in P16:
                    r = _sqrt_m1(pmod)
                    M, n = _block_modp(N, gl, J, (1, 1), pmod, r, Hbuild=Hb)
                    # recentre at the frozen root -4*gbar: M~ = L_block + 4*gbar
                    for i2 in range(n):
                        M[i2][i2] = (M[i2][i2] + 2 * gbar2) % pmod
                    nl, P = [], [row[:] for row in M]
                    for _ in range(3):
                        nl.append(n - _rank_modp(P, pmod))
                        P = _matmul_modp(P, M, pmod)
                    seen.append(tuple(nl))
                    ok &= (nl == [want, want, want])
            check(f"N={N} {cname} gbar={'0' if tg == 0 else '0.09'}: "
                  f"multiplicity {want}, semisimple", ok, f"nullities {sorted(set(seen))}")

# (b) the mechanism, entry-wise and without an eigensolver: at gbar = 0 the mirror
#     identity of G1 loses its defect, so M~ is tauQ-odd on the WHOLE corner block,
#     diagonal cells included, and the index that bounds the kernel is trace(tauQ) = N.
for N in range(3, 8):
    gl = r90_profile(N, tg=0.0)
    check(f"N={N} zero-mean profile is on the locus with gbar = 0",
          all(abs(gl[l] + gl[N - 1 - l]) < 1e-15 for l in range(N))
          and abs(sum(gl)) < 1e-15, f"profile {gl}")
    K, G = corner_pieces(N, gl)
    M = 0.83 * K - 2 * G                      # M~ = L_block + 4*gbar = L_block here
    TQ = tauQ_perm(N)
    resid = np.max(np.abs(TQ @ M @ TQ + M))
    check(f"N={N} M~ is tauQ-odd on the whole block (no even defect)",
          resid < 1e-12, f"residual {resid:.1e}")
    # dim(+) - dim(-) for an involution IS its trace, so no eigensolver is needed and none
    # is used: the count below is a sum of N^2 integers.
    index = int(round(np.trace(TQ)))
    check(f"N={N} the index the count attains is dim(+) - dim(-) = trace(tauQ) = {N}",
          index == N, f"trace {index}")

# (c) the two mirrors that make the census open. At gbar = 0 the center's |S|-dependence
#     (4*gbar*|S|) is gone, so the recentering that Section 5 could only afford on the
#     corners is free on EVERY block. Two involutions serve, one per diagonal of the block
#     grid, and each has C(N,p) fixed cells, so Section 3.1's index gives >= C(N,p) there:
#       on (p,p)    : tauQ itself, (i,j) -> (R(j), R(i))
#       on (p,N-p)  : tauQ after the two-sided X^N bridge, (i,j) -> (R(~j), R(~i))
#     Both must FAIL to be odd at gbar != 0, which is the control that says gbar is what
#     buys them. Residuals are exact residues mod p, so "odd" here means identically zero.
def _rev(i, N):
    return int(f"{i:0{N}b}"[::-1], 2)


for Hb, cname in ((build_H, "Heisenberg"), (build_H_xy, "XY")):
  for N in (3, 4, 5):
    pmod = P16[0]
    r = _sqrt_m1(pmod)
    full = (1 << N) - 1
    for tg, want_odd in ((0, True), (18, False)):
        gl = _r90_profile_int(N, tg)
        gbar2 = 2 * sum(gl) // N
        odd_pp, odd_anti, fixed_ok = [], [], True
        for pp in range(N + 1):
            for is_tauQ, pq, f in (
                    (True, (pp, pp), lambda c: (_rev(c[1], N), _rev(c[0], N))),
                    (False, (pp, N - pp),
                     lambda c: (_rev(c[1] ^ full, N), _rev(c[0] ^ full, N)))):
                M, n = _block_modp(N, gl, 100, pq, pmod, r, Hbuild=Hb)
                d2 = 1 << N
                pc = [bin(i).count('1') for i in range(d2)]
                cells = [(i, j) for i in range(d2) for j in range(d2)
                         if (pc[i], pc[j]) == pq]
                idx = {c: k for k, c in enumerate(cells)}
                if any(f(c) not in idx for c in cells):
                    continue
                perm = [idx[f(c)] for c in cells]
                # recentre at the root -4*gbar, then test P M P + M == 0
                A = [[(M[a][b] + (2 * gbar2 if a == b else 0)) % pmod for b in range(n)]
                     for a in range(n)]
                resid = max((A[perm[a]][perm[b]] + A[a][b]) % pmod
                            for a in range(n) for b in range(n))
                (odd_pp if is_tauQ else odd_anti).append(resid == 0)
                fixed_ok &= (sum(1 for c in cells if f(c) == c) == math.comb(N, pp))
        lbl = "0" if tg == 0 else "0.09"
        check(f"N={N} {cname} gbar={lbl}: every (p,p) block tauQ-odd = {want_odd}",
              all(o == want_odd for o in odd_pp), f"{odd_pp}")
        check(f"N={N} {cname} gbar={lbl}: every (p,N-p) block odd under the bridge = {want_odd}",
              all(o == want_odd for o in odd_anti), f"{odd_anti}")
        if tg == 0:
            check(f"N={N} {cname} both mirrors have C(N,p) fixed cells", fixed_ok)

# (d) and the census itself: at gbar = 0 the carriers on the Heisenberg chain are exactly
#     those blocks, each holding C(N,p). The bound above is a theorem; that these are the
#     ONLY carriers and that the bound is ATTAINED is what this measures. One prime.
for N in (4, 5, 6):
    gl = _r90_profile_int(N, 0)
    pmod = P16[0]
    r = _sqrt_m1(pmod)
    carriers, mults_ok = [], True
    for pp in range(N + 1):
        for qq in range(N + 1):
            M, n = _block_modp(N, gl, 100, (pp, qq), pmod, r)
            m = n - _rank_modp_np(M, pmod)    # the root is 0 at gbar = 0
            if m:
                carriers.append((pp, qq))
                mults_ok &= (m == math.comb(N, pp))
    want = [(pp, qq) for pp in range(N + 1) for qq in range(N + 1)
            if qq == pp or qq == N - pp]
    check(f"N={N} gbar=0 Heisenberg carriers are q = p and q = N - p "
          f"({len(want)} of {(N + 1) ** 2})", carriers == want, f"got {carriers}")
    check(f"N={N} gbar=0 each carrier holds C(N,p), so the index bound is attained", mults_ok)

# (e) the same census on the XY chain, because Section 12 quotes its figures. The two mirrors of
#     (c) are chain-free (they need only that h is real, symmetric and R-invariant), so the
#     C(N,p) floor holds here too; what the XY chain does NOT do is stop there.
for N in (4, 5):
    gl = _r90_profile_int(N, 0)
    pmod = P16[0]
    r = _sqrt_m1(pmod)
    xy_carriers, floor_ok = [], True
    for pp in range(N + 1):
        for qq in range(N + 1):
            M, n = _block_modp(N, gl, 100, (pp, qq), pmod, r, Hbuild=build_H_xy)
            m = n - _rank_modp_np(M, pmod)
            if m:
                xy_carriers.append((pp, qq))
            # the floor is checked on EVERY two-diagonal block, carrying or not: guarding it
            # behind "if m" would let a block that carries NOTHING pass the floor vacuously.
            if qq == pp or qq == N - pp:
                floor_ok &= (m >= math.comb(N, pp))
    want_xy = 13 if N == 4 else 36
    check(f"N={N} gbar=0 XY carries on {want_xy} of {(N + 1) ** 2} blocks",
          len(xy_carriers) == want_xy, f"got {len(xy_carriers)}: {xy_carriers}")
    check(f"N={N} gbar=0 XY still meets the C(N,p) floor on the two diagonals", floor_ok)

# (f) the zero-mean stratum is NOT semisimple everywhere: it has exceptional couplings of its
#     own, and no cofactor can find them, because q(0) vanishes identically at gbar = 0. On the
#     gate's own N=3 zero-mean profile gamma = (1/25, 0, -1/25) the coefficient of lambda^3 in
#     det(lambda I - Mtilde) is (256/625)*J^4*(75J-2)*(75J+2), so J* = 2/75 is real and nonzero.
#     There the kernel dimensions of Mtilde^k run (3, 4, 5): geometric 3 = N, algebraic 5, ONE
#     JORDAN BLOCK OF SIZE THREE (proof doc Section 9).
#     Scale gamma and J by 75 together (a rank does not see it): gamma -> (3, 0, -3), J* -> 2.
# FIVE powers, not three: (3, 4, 5) alone leaves the block sizes open, since it fixes only
# that some block has size >= 3. The chain has to be seen to STOP for the sizes {3, 1, 1} to
# follow, and it stops at k = 3.
for Jsc, want, label in ((2, (3, 4, 5, 5, 5), "J* = 2/75, the exceptional coupling"),
                         (1, (3, 3, 3, 3, 3), "J = 1/75, control"),
                         (75, (3, 3, 3, 3, 3), "J = 1, control"),
                         (173, (3, 3, 3, 3, 3), "J = 173/75, control")):
    seen = []
    for pmod in P16:
        r = _sqrt_m1(pmod)
        M, n = _block_modp(3, [3, 0, -3], Jsc, (1, 1), pmod, r)
        nl, P = [], [row[:] for row in M]
        for _ in range(5):
            nl.append(n - _rank_modp(P, pmod))
            P = _matmul_modp(P, M, pmod)
        seen.append(tuple(nl))
    check(f"N=3 gbar=0 Heisenberg, {label}: dim ker Mtilde^k = {want}",
          all(t == want for t in seen), f"{seen}")

# and the closed form the coupling comes from, symbolically exact.
g3 = [sp.Rational(1, 25), 0, sp.Rational(-1, 25)]
h3 = [[0, 2, 0], [2, 0, 2], [0, 2, 0]]
for a in range(3):
    deg = (1 if a > 0 else 0) + (1 if a < 2 else 0)
    h3[a][a] = 2 - 2 * deg
Jsym, lamsym = sp.symbols('Jz lamz')
Msym = sp.zeros(9, 9)
for a in range(3):
    for b in range(3):
        i = a * 3 + b
        for c in range(3):
            Msym[c * 3 + b, i] += -sp.I * Jsym * h3[a][c]
            Msym[a * 3 + c, i] += sp.I * Jsym * h3[c][b]
        if a != b:
            Msym[i, i] += -2 * (g3[a] + g3[b])
c3 = sp.Poly(sp.expand((lamsym * sp.eye(9) - Msym).det(method='berkowitz')),
             lamsym).coeff_monomial(lamsym**3)
target3 = sp.Rational(256, 625) * Jsym**4 * (75 * Jsym - 2) * (75 * Jsym + 2)
check("N=3 gbar=0 coefficient of lambda^3 = (256/625) J^4 (75J-2)(75J+2)",
      sp.simplify(c3 - target3) == 0, f"{sp.factor(sp.simplify(c3))}")

# ---------- G17: why the XY chain pairs its arrivals ----------
#
# On the XY chain the corner block carries a second linear involution beside
# tauQ, U: v_(a,b) -> (-1)^(a+b) v_(b,a), the transpose leg of the fold lattice
# composed with the bipartite gauge (PROOF_CODIM1_BY_ADDITIVITY (i) + (iv)).
# It commutes with K (Sigma h Sigma = -h up to the identity), with Gamma and with
# tauQ, and it fixes every diagonal cell with sign +1. So the U = -1 sector holds
# no population cell, the even defect 4 gbar P_D never enters it, and Mtilde is
# tauQ-odd there: in the tauQ-parity split it is [[0, A], [B, 0]], its
# characteristic polynomial is eps^floor(N/2) det(eps^2 - BA), and arrivals at the
# frozen root come in pairs. The U = +1 sector holds every population and
# det(Mtilde|U=+1) = C_N gbar^ceil(N/2) z^(2 floor(N^2/4)), free of the offsets
# (degree = the Section 8 valuation), so it never vanishes at J != 0.

print()
print("G17 the XY sector split: U = gauge-signed transpose, and paired arrivals")
Fr = Fraction
_us_rng = random.Random(17)


def us_h(N, zz):
    h = se_h_frac(N)
    if not zz:
        for a in range(N):
            h[a][a] = Fraction(0)
    return h


def us_block(N, gl, z, zz):
    """Mtilde at J = i z (every entry real), cell (a,b) at index a*N+b."""
    h, n = us_h(N, zz), N * N
    gbar = sum(gl) / N
    M = [[Fraction(0)] * n for _ in range(n)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c]:
                    M[r][c * N + b] += z * h[a][c]
                if h[c][b]:
                    M[r][a * N + c] -= z * h[c][b]
            M[r][r] += 4 * gbar - (2 * (gl[a] + gl[b]) if a != b else 0)
    return M


def us_locus(N, gbar):
    d = [Fraction(0)] * N
    for a in range(N // 2):
        x = Fraction(_us_rng.randint(-9, 9), _us_rng.randint(1, 5))
        d[a], d[N - 1 - a] = x, -x
    return [gbar + x for x in d]


def us_U_commutes(M, N, sgn_perm):
    """[S, M] == 0 for the signed permutation S e_c = sgn * e_perm(c)."""
    n = N * N
    for r in range(n):
        pr, sr = sgn_perm(r)
        for c in range(n):
            pc, sc = sgn_perm(c)
            # (S M S^-1)[pr][pc] = sr sc M[r][c] must equal M[pr][pc]
            if sr * sc * M[r][c] != M[pr][pc]:
                return False
    return True


def us_Uperm(N):
    return lambda r: ((r % N) * N + r // N, (-1) ** (r // N + r % N))


def us_tQperm(N):
    return lambda r: ((N - 1 - r % N) * N + (N - 1 - r // N), 1)


def us_sector(M, N, cols):
    """(P^T P)^-1 P^T M P for orthogonal columns given as {cell: coef}."""
    n = N * N
    MP = []
    for v in cols:
        w = [Fraction(0)] * n
        for c, x in v.items():
            for r in range(n):
                if M[r][c]:
                    w[r] += M[r][c] * x
        MP.append(w)
    out = []
    for u in cols:
        nn = sum(x * x for x in u.values())
        out.append([sum(x * w[c] for c, x in u.items()) / nn for w in MP])
    return out


def us_bases(N):
    R = lambda a: N - 1 - a
    plus = [{a * N + a: 1} for a in range(N)]
    minus_even, minus_odd, seen = [], [], set()
    for a in range(N):
        for b in range(a + 1, N):
            s = (-1) ** (a + b)
            plus.append({a * N + b: 1, b * N + a: s})
            if (a, b) in seen:
                continue
            q = (R(b), R(a))            # tauQ sends m_(a,b) to m_(Rb,Ra), sign +1
            seen |= {(a, b), q}
            ma = {a * N + b: 1, b * N + a: -s}
            if q == (a, b):
                minus_even.append(ma)
            else:
                mq = {q[0] * N + q[1]: 1, q[1] * N + q[0]: -s}
                minus_even.append({**ma, **mq})
                minus_odd.append({**ma, **{k: -x for k, x in mq.items()}})
    return plus, minus_even, minus_odd


def us_dm(rows):
    return DomainMatrix([[sp.QQ(x.numerator, x.denominator) for x in r] for r in rows],
                        (len(rows), len(rows)), sp.QQ)


# (a) U is a symmetry of the XY corner block and commutes with tauQ; the
#     Heisenberg chain breaks it (the ZZ boundary diagonal), which is the control
for N in range(3, 8):
    okX = okH_breaks = okT = True
    for _ in range(2):
        gl = us_locus(N, Fraction(_us_rng.randint(1, 6), _us_rng.randint(1, 3)))
        z = Fraction(_us_rng.randint(1, 9), _us_rng.randint(1, 4))
        okX &= us_U_commutes(us_block(N, gl, z, False), N, us_Uperm(N))
        okH_breaks &= not us_U_commutes(us_block(N, gl, z, True), N, us_Uperm(N))
    Up, Tp = us_Uperm(N), us_tQperm(N)
    for r in range(N * N):          # U tauQ = tauQ U as signed permutations
        a1, s1 = Up(Tp(r)[0])
        a2, s2 = Tp(Up(r)[0])
        okT &= (a1 == a2 and s1 * Tp(r)[1] == s2 * Up(r)[1])
    check(f"N={N}: U commutes with Mtilde on XY, not on Heisenberg, and with tauQ",
          okX and okH_breaks and okT)

# (b) the index moves into the population-free sector: U fixes every diagonal
#     cell with +1, and trace(tauQ | U=-1) = floor(N/2) (one fixed pair {a, R(a)}
#     per balanced pair), so no tax is paid there
for N in range(3, 11):
    plus, me, mo = us_bases(N)
    Tp, Up = us_tQperm(N), us_Uperm(N)
    T = [[Fraction(0)] * (N * N) for _ in range(N * N)]
    for c in range(N * N):
        T[Tp(c)[0]][c] = Fraction(Tp(c)[1])
    Ts = us_sector(T, N, me + mo)
    trace_minus = sum(Ts[i][i] for i in range(len(Ts)))
    # the span is tauQ-invariant: T applied to each basis vector is reproduced
    # exactly by the restricted matrix Ts
    for j, v in enumerate(me + mo):
        tv = {}
        for c, x in v.items():
            tv[Tp(c)[0]] = tv.get(Tp(c)[0], 0) + Tp(c)[1] * x
        back = {}
        for i, u in enumerate(me + mo):
            for c, x in u.items():
                back[c] = back.get(c, 0) + Ts[i][j] * x
        if any(tv.get(c, 0) != back.get(c, 0) for c in set(tv) | set(back)):
            trace_minus = None
    in_minus = all(sum(Up(c)[1] * x * (1 if Up(c)[0] == c2 else 0)
                       for c, x in v.items()) == -v.get(c2, 0)
                   for v in me + mo for c2 in range(N * N))
    check(f"N={N}: U=-1 has no diagonal cell; trace(tauQ|U=-1) = "
          f"{trace_minus} = floor(N/2), tauQ applied to the sector basis",
          trace_minus == N // 2 and in_minus
          and not any(c % (N + 1) == 0 for v in me + mo for c in v)
          and len(plus) + len(me) + len(mo) == N * N)

# (c) the population sector never reaches the root: det(Mtilde|U=+1) is
#     C_N gbar^ceil(N/2) z^(2 floor(N^2/4)), the same C_N for every locus profile
zsym = sp.symbols('z')
for N in range(3, 7):
    plus, _, _ = us_bases(N)
    deg = len(plus)
    polys, consts = [], set()
    for _ in range(2):
        gbar = Fraction(_us_rng.randint(1, 6), _us_rng.randint(1, 3))
        gl = us_locus(N, gbar)
        pts = []
        for zi in range(1, deg + 2):
            d = us_dm(us_sector(us_block(N, gl, Fraction(zi), False), N, plus)).det()
            pts.append((zi, sp.Rational(int(d.numerator), int(d.denominator))))
        p = sp.Poly(sp.interpolate(pts, zsym), zsym)
        polys.append(p)
        if p.is_monomial and p.degree() == 2 * (N * N // 4):
            consts.add(p.LC() / sp.Rational(gbar.numerator, gbar.denominator) ** ((N + 1) // 2))
    check(f"N={N}: det(Mtilde|U=+1) = C_N gbar^{(N + 1) // 2} z^{2 * (N * N // 4)}, "
          f"offset-free, C_N = {consts}",
          len(consts) == 1 and all(p.is_monomial and p.degree() == 2 * (N * N // 4)
                                   for p in polys),
          f"{[p.as_expr() for p in polys]}")

# (d) U = -1 in the tauQ-parity split is exactly [[0, A], [B, 0]], so its
#     characteristic polynomial has only the powers eps^(floor(N/2) + 2k); off
#     the R90 locus the diagonal blocks are not zero (the control that can fail)
for N in range(3, 8):
    _, me, mo = us_bases(N)
    ne = len(me)
    ok = True
    for onlocus in (True, False):
        gl = us_locus(N, Fraction(_us_rng.randint(1, 6)))
        if not onlocus:
            gl[0] += Fraction(1, 7)
        Ms = us_sector(us_block(N, gl, Fraction(_us_rng.randint(1, 9), 3), False),
                       N, me + mo)
        zero_diag = all(Ms[i][j] == 0 for i in range(len(Ms)) for j in range(len(Ms))
                        if (i < ne) == (j < ne))
        cp = [sp.Rational(int(c.numerator), int(c.denominator))
              for c in us_dm(Ms).charpoly()][::-1]
        parity_ok = all(c == 0 for k, c in enumerate(cp) if (k - N // 2) % 2)
        if onlocus:   # and the frozen factor eps^floor(N/2) divides it
            parity_ok = parity_ok and all(c == 0 for c in cp[:N // 2])
        # off the locus U is still a symmetry (Gamma stays swap-symmetric), so the
        # sector exists, but tauQ-oddness fails and the pairing breaks with it,
        # except at N = 4: there 4 gbar = sigma, the rate of the pair {a,b} is
        # (g_c + g_d) - (g_a + g_b), its complement carries the negative, and the
        # U = -1 charpoly stays even in eps at every profile (the Hodge star, G18(c))
        ok &= ((zero_diag and parity_ok) if onlocus
               else (not zero_diag and parity_ok == (N == 4)))
    check(f"N={N}: Mtilde|U=-1 = [[0,A],[B,0]], charpoly in eps^(floor(N/2)+2k); "
          "off the locus the diagonal blocks return and the pairing "
          + ("survives (the N = 4 complement)" if N == 4 else "breaks"), ok)

# (e) the chain at an exceptional coupling, exactly: N = 4 XY on (1, 3/2, 1/2, 1)
#     at J* = 1/2 (z* = -i/2): rank A = rank B = 2 = full column rank, BA
#     singular, and the explicit chain (x,0) -> (0,v) -> (Av,0) -> 0 with Bx = v,
#     which is the size-three block; geometric count stays floor(N/2) = 2
N = 4
_, me, mo = us_bases(N)
ne, no = len(me), len(mo)
gl = [Fr(1), Fr(3, 2), Fr(1, 2), Fr(1)]
Mz = [[sp.Rational(x.numerator, x.denominator) for x in r]
      for r in us_sector(us_block(N, gl, Fr(1), False), N, me + mo)]
Mr = [[sp.Rational(x.numerator, x.denominator) for x in r]
      for r in us_sector(us_block(N, gl, Fr(0), False), N, me + mo)]
zstar = -sp.I / 2
Mst = sp.Matrix(ne + no, ne + no, lambda i, j: Mr[i][j] + zstar * (Mz[i][j] - Mr[i][j]))
A, B = Mst[:ne, ne:], Mst[ne:, :ne]
BA = sp.simplify(B * A)
v = BA.nullspace()
ok = A.rank() == no and B.rank() == no and len(v) == 1
if ok:
    v = v[0]
    sol = sp.Matrix(sp.symbols(f'x0:{ne}'))
    eqs = sp.solve(list(B * sol - v), list(sol), dict=True)
    x = sol.subs(eqs[0]).subs({s: 0 for s in sol})
    top = sp.Matrix.vstack(x, sp.zeros(no, 1))
    mid = sp.Matrix.vstack(sp.zeros(ne, 1), v)
    bot = sp.Matrix.vstack(A * v, sp.zeros(no, 1))
    ok = (sp.simplify(Mst * top - mid) == sp.zeros(ne + no, 1)
          and sp.simplify(Mst * mid - bot) == sp.zeros(ne + no, 1)
          and sp.simplify(Mst * bot) == sp.zeros(ne + no, 1)
          and sp.simplify(A * v) != sp.zeros(ne, 1))
    null1 = ne + no - Mst.rank(simplify=True)
    ok &= null1 == N // 2
    # the chain's eigenvector, written in the cell basis, is isotropic: w^T w = 0
    wcell = {}
    for i, u in enumerate(me + mo):
        for c, xv in u.items():
            wcell[c] = wcell.get(c, 0) + bot[i] * xv
    ok &= sp.simplify(sum(x * x for x in wcell.values())) == 0 and any(
        sp.simplify(x) != 0 for x in wcell.values())
check("N=4 XY (1,3/2,1/2,1) at J* = 1/2: A full column rank, B full row rank, BA singular, "
      "the explicit chain (x,0) -> (0,v) -> (Av,0) -> 0, geometric 2, and its "
      "eigenvector isotropic in the cell basis", ok)

# (f) N = 4, symbolically in all four rates: the U = -1 charpoly is even in eps at
#     EVERY profile (the pair {a,b} and its complement carry opposite recentered
#     rates, since 4 gbar = sigma there), and its constant term is
#     -(g0-g1-g2+g3)^2 (4J^2 + (g0-g3)^2 - (g1-g2)^2)^2 (hopping 2, J = i z)
g4 = sp.symbols('g0:4')
pairs4 = [(a, b) for a in range(4) for b in range(a + 1, 4)]
ix4 = {pq: i for i, pq in enumerate(pairs4)}
h4 = us_h(4, False)
rows4 = [[sp.Integer(0)] * 6 for _ in range(6)]
for (a, b), j in ix4.items():
    for (x0, y0), cf in (((a, b), 1), ((b, a), -(-1) ** (a + b))):
        out = {}
        for k in range(4):
            if h4[x0][k]:
                out[(k, y0)] = out.get((k, y0), 0) + zsym * int(h4[k][x0]) * cf
            if h4[k][y0]:
                out[(x0, k)] = out.get((x0, k), 0) - zsym * int(h4[y0][k]) * cf
        out[(x0, y0)] = out.get((x0, y0), 0) + (sum(g4) - 2 * (g4[x0] + g4[y0])) * cf
        for (x1, y1), val in out.items():
            if x1 < y1:
                rows4[ix4[(x1, y1)]][j] += val
cp4 = [sp.expand(DomainMatrix.from_list_sympy(6, 6, rows4).domain.to_sympy(c))
       for c in DomainMatrix.from_list_sympy(6, 6, rows4).charpoly()][::-1]
c0 = sp.expand(cp4[0].subs(zsym, -sp.I * Js))
target4 = -(g4[0] - g4[1] - g4[2] + g4[3]) ** 2 * (
    4 * Js ** 2 + (g4[0] - g4[3]) ** 2 - (g4[1] - g4[2]) ** 2) ** 2
check("N=4 XY U=-1, symbolic in all four rates: charpoly even in eps, constant "
      "term -(g0-g1-g2+g3)^2 (4J^2 + (g0-g3)^2 - (g1-g2)^2)^2",
      all(cp4[k] == 0 for k in (1, 3, 5)) and sp.expand(c0 - target4) == 0)

# (g) at gbar = 0 no U is needed: Mtilde = X is tauQ-odd on the whole block, so on
#     BOTH chains the characteristic polynomial runs in eps^(N+2k) only; the
#     control at gbar != 0 (the even defect back) breaks it
for N, gz in ((3, [Fr(1, 25), Fr(0), Fr(-1, 25)]), (4, [Fr(1), Fr(-2), Fr(2), Fr(-1)]),
              (5, [Fr(3), Fr(-1), Fr(0), Fr(1), Fr(-3)])):
    for zz, name in ((True, "Heisenberg"), (False, "XY")):
        res = []
        for shift in (Fr(0), Fr(1, 3)):
            M = us_block(N, [x + shift for x in gz], Fr(2, 7), zz)
            cp = [sp.Rational(int(c.numerator), int(c.denominator))
                  for c in us_dm(M).charpoly()][::-1]
            res.append(all(c == 0 for k, c in enumerate(cp) if (k - N) % 2 or k < N))
        check(f"N={N} {name} gbar=0: whole-block charpoly in eps^(N+2k); broken at gbar=1/3",
              res == [True, False], f"{res}")

# ---------- G18: the population-free sector is two free fermions ----------
#
# Write rho' = rho Sigma, Sigma = diag((-1)^a). Then U acts as plain transposition
# on rho', so U = -1 is the antisymmetric rho', that is Lambda^2(C^N), and on the
# XY chain (Sigma h Sigma = -h) the off-diagonal part of Mtilde reads
# rho' -> m rho' + rho' m with the single-particle matrix m = z h - 2 Delta
# (J = i z as in G17, Delta = diag(g_l - gbar), tr m = 0). Antisymmetric rho'
# has no diagonal, so the population correction never enters: the sector is the
# two-fermion operator D_m, with spectrum {mu_i + mu_j, i < j} at EVERY profile.
# On the locus Sigma R m R Sigma = -m, so mu pairs with -mu and the frozen modes
# are the floor(N/2) sums mu + (-mu); the Jordan structure at the root follows
# from that of m, which on a path is non-derogatory (PROOF_EDGE_BLOCK_DEFECTIVE_
# UNDER_PROFILE, Lemma A): J_p(mu) (x) J_p(-mu) gives blocks 2p-1, 2p-3, ..., 1,
# and Lambda^2 J_p(0) gives 2p-3, 2p-7, ... (the antisymmetric half of p (x) p).

print()
print("G18 the U = -1 sector is two free fermions: Lambda^2 of m = z h - 2 Delta")
_ff_rng = random.Random(18)


def ff_m(N, gl, z):
    h, gbar = us_h(N, False), sum(gl) / N
    return [[z * h[a][b] - (2 * (gl[a] - gbar) if a == b else 0) for b in range(N)]
            for a in range(N)]


def ff_pair_basis(N):
    """U = -1 cell vectors indexed by pairs a < b: rho = rho' Sigma, rho' = E_ab - E_ba."""
    return [{a * N + b: (-1) ** b, b * N + a: -(-1) ** a}
            for a in range(N) for b in range(a + 1, N)]


def ff_wedge_op(N, m):
    """D_m on Lambda^2 in the basis e_a ^ e_b (a < b)."""
    pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
    ix = {p: i for i, p in enumerate(pairs)}
    D = [[Fraction(0)] * len(pairs) for _ in pairs]
    for (a, b), j in ix.items():
        for c in range(N):
            for (x, y), cf in (((c, b), m[c][a]), ((a, c), m[c][b])):
                if cf and x != y:
                    D[ix[(min(x, y), max(x, y))]][j] += cf if x < y else -cf
    return D


def ff_random_profile(N, on_locus):
    gl = us_locus(N, Fraction(_ff_rng.randint(1, 6), _ff_rng.randint(1, 3)))
    if not on_locus:   # one site moved: the pair (0, N-1) no longer balances
        gl[0] += Fraction(1, 7)
    return gl


def ff_in_span(M, basis, N):
    """Coefficients of M on the orthogonal basis, and whether M maps the span into itself."""
    coefs, ok = [], True
    for v in basis:
        img = [sum(M[r][c] * x for c, x in v.items()) for r in range(N * N)]
        coef = [sum(img[c] * x for c, x in u.items()) / sum(x * x for x in u.values())
                for u in basis]
        back = [Fraction(0)] * (N * N)
        for i, u in enumerate(basis):
            for c, x in u.items():
                back[c] += coef[i] * x
        ok &= img == back
        coefs.append(coef)
    return [list(r) for r in zip(*coefs)], ok


# (a) the sector IS D_m, entry by entry, on and off the locus; the control is the
#     Heisenberg chain, whose block does not even keep the span invariant
for N in range(3, 8):
    ok_xy = ok_h = True
    basis = ff_pair_basis(N)
    for on in (True, False):
        gl = ff_random_profile(N, on)
        z = Fraction(_ff_rng.randint(1, 9), _ff_rng.randint(1, 4))
        Ms, inv = ff_in_span(us_block(N, gl, z, False), basis, N)
        ok_xy &= inv and Ms == ff_wedge_op(N, ff_m(N, gl, z))
        ok_h &= not ff_in_span(us_block(N, gl, z, True), basis, N)[1]
    check(f"N={N}: XY U=-1 sector = D_m on Lambda^2 exactly (on and off the locus); "
          "Heisenberg leaves the span", ok_xy and ok_h)

# (b) on the locus Sigma R m R Sigma = -m exactly (so the single-particle spectrum
#     is symmetric and the frozen modes are the floor(N/2) sums mu + (-mu)); off
#     the locus it fails
for N in range(3, 9):
    res = []
    for on in (True, False):
        gl = ff_random_profile(N, on)
        m = ff_m(N, gl, Fraction(_ff_rng.randint(1, 9), 5))
        res.append(all((-1) ** (a + b) * m[N - 1 - a][N - 1 - b] == -m[a][b]
                       for a in range(N) for b in range(N)))
    check(f"N={N}: Sigma R m R Sigma = -m on the locus, not off it", res == [True, False])

# (c) N = 4, the pair-complement duality of Section 9.2: the Hodge
#     star e_a^e_b -> sgn(a,b,c,d) e_c^e_d anticommutes with D_m exactly when
#     tr m = 0, which the recentering 4 gbar guarantees at every profile; adding
#     a trace breaks it
pairs4 = [(a, b) for a in range(4) for b in range(a + 1, 4)]


def ff_perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def ff_matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))]
            for i in range(len(A))]


star = [[Fraction(0)] * 6 for _ in range(6)]
for j, (a, b) in enumerate(pairs4):
    c, d = [x for x in range(4) if x not in (a, b)]
    star[pairs4.index((c, d))][j] = Fraction(ff_perm_sign((a, b, c, d)))
ok = True
for on in (True, False, False):
    gl = ff_random_profile(4, on)
    m = ff_m(4, gl, Fraction(_ff_rng.randint(1, 9), 4))
    for trace, want in ((0, True), (1, False)):
        mt = [[m[a][b] + (trace if a == b else 0) for b in range(4)] for a in range(4)]
        D = ff_wedge_op(4, mt)
        SD, DS = ff_matmul(star, D), ff_matmul(D, star)
        ok &= all(SD[i][j] == -DS[i][j] for i in range(6) for j in range(6)) == want
# the general identity behind it, star D_m star^-1 = tr(m) - D_(m^T), on a random
# NON-symmetric integer m (star^-1 = star on Lambda^2(C^4), star^2 = +1)
mg = [[Fraction(_ff_rng.randint(-9, 9)) for _ in range(4)] for _ in range(4)]
lhs = ff_matmul(ff_matmul(star, ff_wedge_op(4, mg)), star)
Dt = ff_wedge_op(4, [[mg[b][a] for b in range(4)] for a in range(4)])
trm = sum(mg[a][a] for a in range(4))
ok &= ff_matmul(star, star) == [[Fraction(int(i == j)) for j in range(6)] for i in range(6)]
ok &= all(lhs[i][j] == (trm if i == j else 0) - Dt[i][j] for i in range(6) for j in range(6))
check("N=4: the Hodge star anticommutes with the U=-1 sector at every profile "
      "(tr m = 0), and not once a trace is added; star D_m star^-1 = tr(m) - D_(m^T) "
      "for a non-symmetric m", ok)


# (d) the Jordan structure at the frozen root, predicted from m alone and read
#     off the whole corner block exactly
def ff_cg_blocks(jordan_m):
    """Root blocks of D_m on Lambda^2 from m's Jordan data {mu: size} (one block
    per eigenvalue, m being non-derogatory)."""
    out = []
    for mu, p in jordan_m.items():
        if mu == 0:
            out += [2 * p - 3 - 4 * k for k in range(p) if 2 * p - 3 - 4 * k >= 1]
        elif sp.im(mu) > 0 or (sp.im(mu) == 0 and mu > 0):
            q = jordan_m.get(-mu, 0)
            out += [p + q - 1 - 2 * k for k in range(min(p, q))]
    return sorted(out, reverse=True)


def ff_kdims(blocks, kmax):
    return [sum(min(b, k) for b in blocks) for k in range(1, kmax + 1)]


def ff_block_real(N, gl, J, zz):
    """D Mtilde D^-1 with D = diag(i^(a+b)) at REAL coupling J: every entry real."""
    h, n = us_h(N, zz), N * N
    gbar = sum(gl) / sp.Integer(N)
    M = [[sp.Integer(0)] * n for _ in range(n)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[c][a]:   # -iJ h_ca v_(c,b), phase i^((c+b)-(a+b))
                    M[c * N + b][r] += -sp.I * J * int(h[c][a]) * sp.I ** (c - a)
                if h[b][c]:   # +iJ h_bc v_(a,c), phase i^((a+c)-(a+b))
                    M[a * N + c][r] += sp.I * J * int(h[b][c]) * sp.I ** (c - b)
            M[r][r] += 4 * gbar - (2 * (gl[a] + gl[b]) if a != b else 0)
    return [[sp.expand(e) for e in row] for row in M]


def ff_exact_kdims(M, K, kmax):
    n = len(M)
    DM = DomainMatrix.from_list_sympy(n, n, M).convert_to(K)
    P, dims = DM, []
    for _ in range(kmax):
        dims.append(n - P.rank())
        P = P * DM
    return dims


tq, lamq = sp.symbols('t lamq')
ff_points = [
    # the two exceptional couplings G12 reads, predicted from m
    ("N=3 (1/2,1,3/2), J*=1/(2 sqrt2)", 3, [sp.Rational(1, 2), 1, sp.Rational(3, 2)],
     1 / (2 * sp.sqrt(2)), sp.QQ.algebraic_field(sp.sqrt(2)), [3]),
    ("N=4 (1,3/2,1/2,1), J*=1/2", 4, [1, sp.Rational(3, 2), sp.Rational(1, 2), 1],
     sp.Rational(1, 2), sp.QQ, [3, 1]),
    # the exception at zero: m carries J_2(0) (a pair meeting at zero, even N),
    # which is an exceptional point of m but NOT an exceptional coupling
    ("N=4 (3,2,2,1), J=1 (m has J_2(0))", 4, [3, 2, 2, 1], sp.Integer(1), sp.QQ, [1, 1]),
]
# the nilpotent-m points: offsets (1, t, (0,) -t, -1) about gbar = 2, where m's
# characteristic polynomial is lamq^N exactly. N = 4: J^2 = (1+t^2)/3 with
# t^4 + 6t^3 + 8t^2 + 6t - 2 = 0; N = 5: J^2 = (1+t^2)/4 with
# 3t^4 + 8t^3 + 14t^2 + 8t - 5 = 0; the real root in (0, 1) in both
for N, quart, jd in ((4, tq**4 + 6 * tq**3 + 8 * tq**2 + 6 * tq - 2, 3),
                     (5, 3 * tq**4 + 8 * tq**3 + 14 * tq**2 + 8 * tq - 5, 4)):
    T = [r for r in sp.Poly(quart, tq).all_roots() if r.is_real and 0 < r < 1][0]
    s = sp.sqrt((1 + T**2) / jd)
    gl = [3, 2 + T] + ([2] if N == 5 else []) + [2 - T, 1]
    ff_points.append((f"N={N} nilpotent m, J*^2=(1+t^2)/{jd}", N, gl, s,
                      sp.QQ.algebraic_field(T, s), [2 * N - 3, 2 * N - 7]))

for name, N, gl, J, K, want in ff_points:
    gbar = sum(gl) / sp.Integer(N)
    hN = us_h(N, False)
    # m at real J, in the same field K (entries -iJ h are handled by the
    # similarity diag(i^a), which turns -iJ h into the real J h with signs)
    mr = sp.Matrix(N, N, lambda a, b: sp.I ** (a - b) * (-sp.I) * J * int(hN[a][b])
                   - (2 * (gl[a] - gbar) if a == b else 0))
    mr = mr.applyfunc(sp.expand)
    mD = DomainMatrix.from_list_sympy(N, N, mr.tolist()).convert_to(K)
    cpm = [K.to_sympy(c) for c in mD.charpoly()]
    nilpotent = all(c == 0 for c in cpm[1:])
    if nilpotent:
        jm = {sp.Integer(0): N}
        nonderog = mD.rank() == N - 1
    else:
        roots = sp.roots(sp.Poly(sum(c * lamq ** (N - k) for k, c in enumerate(cpm)), lamq))
        jm = {sp.nsimplify(r): k for r, k in roots.items()}
        nonderog = all((mr - r * sp.eye(N)).rank(simplify=True) == N - 1 for r in roots)
    blocks = ff_cg_blocks(jm)
    pred = ff_kdims(blocks, 2 * N)
    got = ff_exact_kdims(ff_block_real(N, gl, J, False), K, 2 * N)
    check(f"{name}: m non-derogatory, Jordan data {dict(jm)}; root blocks {blocks} "
          f"predict the kernel dims read exactly off the whole corner block",
          nonderog and blocks == want and pred == got and min(gl) >= 0
          and (max(blocks) == 2 * N - 3) == nilpotent, f"exact {got}")


# (e) the sector is the block (2,0), recentered: built from the SPIN chain
#     (the flip-flop of XX + YY on two-excitation bit strings, no fermions, rate
#     -2 sum of the excited sites' gamma), L|(2,0) + 4 gbar equals D_m entry by
#     entry, on and off the locus. So the population-free half of the corner and
#     the block (2,0) are one operator; SO4's S+ is the map that carries the one
#     onto the other (its Lemma 2.5 on this sector)
for N in range(3, 8):
    ok = True
    pairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
    ix = {p: i for i, p in enumerate(pairs)}
    for gl in (ff_random_profile(N, True), ff_random_profile(N, False),
               us_locus(N, Fraction(0))):   # the last on the zero-mean stratum
        z = Fraction(_ff_rng.randint(1, 9), _ff_rng.randint(1, 4))
        gbar = sum(gl) / N
        L20 = [[Fraction(0)] * len(pairs) for _ in pairs]
        for (a, b), j in ix.items():
            bits = (1 << a) | (1 << b)
            for l in range(N - 1):   # bond (l, l+1): XX + YY flips a 01/10 pair, amplitude 2
                if ((bits >> l) & 1) != ((bits >> (l + 1)) & 1):
                    nb = bits ^ (1 << l) ^ (1 << (l + 1))
                    c, d = [k for k in range(N) if (nb >> k) & 1]
                    L20[ix[(c, d)]][j] += z * 2   # -iJ H at J = i z
            L20[j][j] += -2 * (gl[a] + gl[b]) + 4 * gbar
        ok &= L20 == ff_wedge_op(N, ff_m(N, gl, z))
    check(f"N={N}: L|(2,0) + 4 gbar = D_m from the spin chain, exactly (on and off the "
          "locus, and at gbar = 0)", ok)

# (f) so the block (2,0) inherits the corner's count; at the uniform point m = z h
#     has a simple spectrum and the root's algebraic multiplicity there is exactly
#     floor(N/2) at every z != 0 (sampled), read from the characteristic polynomial
for N in range(3, 8):
    mults = []
    for zi in (Fraction(1, 3), Fraction(2), Fraction(7, 5)):
        cp = [sp.Rational(int(c.numerator), int(c.denominator))
              for c in us_dm(ff_wedge_op(N, ff_m(N, [Fraction(1)] * N, zi))).charpoly()][::-1]
        mults.append(next(k for k, c in enumerate(cp) if c != 0))
    check(f"N={N}: uniform point, block (2,0) carries -4 gbar with algebraic multiplicity "
          f"{mults} = floor(N/2)", all(x == N // 2 for x in mults))

# ---------- G19: which Heisenberg profiles carry a larger block at the root ----------
# Proof doc Section 9.3. On the Heisenberg chain k eigenvalues arrive at the root
# together where the cofactor q(0) and the next k - 1 coefficients of det(eps - Mtilde)
# vanish at one coupling. Two structural facts make that a finite problem: q(0) sees
# gbar only through its monomial (Section 6), and the next coefficient, after its own
# monomial, is LINEAR in gbar^2, so each exceptional coupling fixes gbar^2 uniquely.
# Mtilde is homogeneous of degree one in (J, gamma), so a carrier is a point of the
# projective space of (J : gbar : offsets), of dimension floor(N/2) + 1. Block
# sizes are read as kernel dimensions of powers, never from the coefficients alone:
# exactly over GF(p) (a nullity mod p can only overstate; the lower bounds are the
# pencil's floor(N/2) for the geometric count and the vanishing coefficients for the
# algebraic one, and Galois conjugates share every rank), or, where the carrier is
# known only numerically (N = 6, 7), by a precision law: at a point correct to D
# digits the zero singular values of Mtilde^k sit at ~10^-D and fall with D, while the
# others do not move.

print()
print("G19 the Heisenberg chain: which profiles carry a larger block at the root")
import mpmath as mp  # noqa: E402

hw_, hG_, hs_ = sp.symbols('w G s')


def hb_core(e):
    """Strip the monomial in (J, g) and pass to w = J^2, G = g^2 (must be even)."""
    p = sp.Poly(sp.expand(e), Js, gs)
    mj = min(m[0] for m in p.monoms())
    mg = min(m[1] for m in p.monoms())
    out = 0
    for (a, b), c in p.terms():
        assert (a - mj) % 2 == 0 and (b - mg) % 2 == 0, "not even in J, g"
        out += c * hw_ ** ((a - mj) // 2) * hG_ ** ((b - mg) // 2)
    return sp.expand(out)


def hb_null(M, p):
    M = [r[:] for r in M]
    n, rk = len(M), 0
    for c in range(n):
        piv = next((i for i in range(rk, n) if M[i][c] % p), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = pow(M[rk][c], p - 2, p)
        for i in range(n):
            if i != rk and M[i][c] % p:
                f = M[i][c] * inv % p
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return n - rk


def hb_chain_modp(N, gl, J, p, kmax=8):
    """Nullities of Mtilde^k mod p (Heisenberg), J and the rates given mod p."""
    iu = next(x for x in range(2, p) if x * x % p == p - 1)
    h, n = se_h_frac(N), N * N
    gb = sum(gl) * pow(N, p - 2, p) % p
    M = [[0] * n for _ in range(n)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c]:
                    M[r][c * N + b] = (M[r][c * N + b] - iu * J * int(h[a][c])) % p
                if h[c][b]:
                    M[r][a * N + c] = (M[r][a * N + c] + iu * J * int(h[c][b])) % p
            if a != b:
                M[r][r] = (M[r][r] - 2 * (gl[a] + gl[b])) % p
            M[r][r] = (M[r][r] + 4 * gb) % p
    P, out = M, [hb_null(M, p)]
    Mt = list(zip(*M))
    for _ in range(kmax - 1):
        P = [[sum(x * y for x, y in zip(row, col)) % p for col in Mt] for row in P]
        out.append(hb_null(P, p))
        if out[-1] == out[-2]:
            return tuple(out)
    raise AssertionError(f"no plateau by power {kmax}: {out}")


def hb_sqrt(a, p):
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    return int(sp.sqrt_mod(a, p))


def hb_profile(N, g, d):
    """Locus profile, offsets d for the outer pairs, centre at g at odd N."""
    mid = [g] if N % 2 else []
    return [g + x for x in d] + mid + [g - x for x in reversed(d)]


def hb_w_core(F):
    """q(0) in w with its factor w^k (the root J = 0) removed."""
    Fw = sp.Poly(F, hw_)
    k = min(m[0] for m in Fw.monoms())
    return sp.Poly(sp.expand(Fw.as_expr() / hw_ ** k), hw_)


def hb_modp_carrier(N, F, P0, P1, d, primes=2):
    """F, P0, P1 in w at a fixed rational direction d. At primes p = 1 mod 4 with a
    root w0 of F where G0 = -P0/P1 and w0 are squares, read the chain at both signs
    of g and at a control coupling. The reading stands for the real carrier only
    because F (without its w^k) is irreducible over Q, so every root w0 mod p is a
    reduction of a conjugate of it; the caller checks that. Returns the chains."""
    Fw, A, B = hb_w_core(F), sp.Poly(P0, hw_), sp.Poly(P1, hw_)
    seen = []
    for p in sp.primerange(10007, 400000):
        if p % 4 != 1:
            continue
        roots = [x for x in range(1, p) if Fw.eval(x) % p == 0]
        for w0 in roots:
            b1 = int(B.eval(w0)) % p
            if b1 == 0:
                continue
            G0 = -int(A.eval(w0)) * pow(b1, p - 2, p) % p
            gv, Jv = hb_sqrt(G0, p), hb_sqrt(w0, p)
            if not gv or not Jv:
                continue
            for sg in (gv, p - gv):
                gl = [x % p for x in hb_profile(N, sg, d)]
                seen.append((hb_chain_modp(N, gl, Jv, p), hb_chain_modp(N, gl, Jv + 1, p)))
            break
        else:
            continue
        if len(seen) >= 2 * primes:
            break
    return seen


def hb_real_carriers(F, P0, P1, bound, dps=50):
    """Real carriers at a fixed direction: (w*, G*, margin) for every positive root
    of F, G* = -P0/P1 there, margin = G* - bound (>= 0 means non-negative rates)."""
    out = []
    for r in sp.Poly(F, hw_).real_roots():
        if not r.is_positive:
            continue
        Gv = sp.N(-(P0 / P1).subs(hw_, r), dps)
        out.append((sp.N(r, dps), Gv, sp.N(Gv - bound, dps)))
    return out


# (a) N = 4, the 3x3 carriers, decided exactly. Direction s = d2/d1, d1 = 1; by
#     homogeneity (d, g, J) -> (-d, -g, -J) the directions d and -d carry the same
#     (w, G), so s covers every direction but d1 = 0, which is taken separately.
F4 = hb_core(cH[2]).subs({d1s: 1, d2s: hs_})
P4 = hb_core(cH[3]).subs({d1s: 1, d2s: hs_})
check("N=4: q(0) is free of gbar after its monomial, and the next coefficient is "
      "linear in gbar^2", sp.degree(F4, hG_) == 0 and sp.degree(P4, hG_) == 1)
P40 = sp.expand(P4.subs(hG_, 0))
P41 = sp.expand((P4 - P40) / hG_)
F4d = sp.Poly(hb_core(cH[2]).subs({d1s: 0, d2s: 1}), hw_)
check("N=4: the direction d1 = 0 has no real exceptional coupling (q(0) ~ 8w^2 - 4w + 1)",
      F4d.monic() == sp.Poly(8 * hw_ ** 2 - 4 * hw_ + 1, hw_).monic() and F4d.count_roots() == 0,
      f"{F4d.as_expr()}")
crit, zero_res, poles = set(), [], set()
for name, e in (("face G = d1^2", sp.resultant(F4, P40 + P41, hw_)),
                ("face G = d2^2", sp.resultant(F4, P40 + hs_ ** 2 * P41, hw_)),
                ("poles", sp.resultant(F4, P41, hw_)), ("branch points", sp.discriminant(F4, hw_)),
                ("w = 0", F4.subs(hw_, 0)), ("leading coefficient", sp.Poly(F4, hw_).LC())):
    ep = sp.Poly(sp.expand(e), hs_)
    if ep.is_zero:
        zero_res.append(name)
    elif ep.degree() > 0:
        rr = ep.real_roots()
        crit.update(rr)
        if name == "poles":
            poles.update(float(x) for x in rr)
# the same irrational direction met by two resultants is one direction: deduplicate by
# value to 50 digits (two distinct roots agreeing that far would merge, and the count of
# eleven below would then fail rather than pass)
crit = sorted({sp.N(r, 50): r for r in crit}.values(), key=float)
check("N=4: no condition of the cell decomposition vanishes identically in the direction, "
      "and it has exactly eleven critical directions", not zero_res and len(crit) == 11,
      f"{len(crit)} critical, identically zero: {zero_res}")
# where q(0), P0 and P1 share a root the second arrival would come at EVERY gbar (the
# N = 5 d1 = 0 case below); at N = 4 that happens only at w = 0, which is J = 0
gid = sp.gcd(sp.Poly(sp.resultant(F4, P40, hw_), hs_), sp.Poly(sp.resultant(F4, P41, hw_), hs_))
id_roots = []
gid_rational = all(r.is_rational for r in gid.real_roots())
for r in gid.real_roots():
    cg = sp.gcd(sp.gcd(sp.Poly(F4.subs(hs_, r), hw_), sp.Poly(P40.subs(hs_, r), hw_)),
                sp.Poly(P41.subs(hs_, r), hw_))
    id_roots += list(sp.roots(cg).keys()) if cg.degree() > 0 else []
check("N=4: at every real direction the next coefficient vanishes identically in gbar at a "
      "root of q(0) only at w = 0 (J = 0), so no coupling carries a second arrival at every mean rate",
      gid_rational and set(id_roots) <= {0}, f"common roots {sorted(set(id_roots))}")
samples = [sp.floor(crit[0]) - 1, sp.ceiling(crit[-1]) + 1]
for a, b in zip(crit, crit[1:]):
    samples.append((sp.Rational(str(sp.N(a, 30))) + sp.Rational(str(sp.N(b, 30)))) / 2)
n_nonneg, n_branch = 0, 0
for sv in samples:
    for wv, Gv, _ in hb_real_carriers(F4.subs(hs_, sv), P40.subs(hs_, sv), P41.subs(hs_, sv), 0):
        n_branch += 1
        n_nonneg += bool(min(Gv - 1, Gv - sv ** 2) >= 0)
check(f"N=4: between the {len(crit)} critical directions (boundary crossings G = d1^2, "
      "G = d2^2, poles, branch points) no 3x3 carrier has non-negative rates",
      n_nonneg == 0 and n_branch > 0, f"{n_branch} branches sampled, {n_nonneg} non-negative")
mp.mp.dps = 60
fc = [sp.lambdify(hs_, c, 'mpmath') for c in sp.Poly(F4, hw_).all_coeffs()]
f0, f1 = sp.lambdify((hw_, hs_), P40, 'mpmath'), sp.lambdify((hw_, hs_), P41, 'mpmath')
# At a branch point q(0) has a double root, which s rounded to the working 60 digits
# splits into a pair with imaginary parts near 10^-30 (1.9e-31 measured at s = -1.646),
# the square root of the rounding; a genuinely complex root here has |Im| of order
# one (the check below finds none at all here). So a root counts as real below 10^-25, five orders above
# the split. At a pole direction P1 vanishes at a root of q(0) and gbar^2 is infinite there
# (no carrier); P1 then reads at the rounding of s, near 10^-60 against 1 + |P0|, and
# below 10^-25 of that it is recorded as a pole, not divided by.
at_crit, pole_hits, im_complex = [], 0, []
for r in crit:
    rv = mp.mpf(str(sp.N(r, 70)))
    for wr in mp.polyroots([c(rv) for c in fc], maxsteps=500, extraprec=300):
        if abs(mp.im(wr)) > mp.mpf(10) ** -25:
            im_complex.append(abs(mp.im(wr)))
            continue
        if mp.re(wr) <= mp.mpf(10) ** -25:
            continue
        wv = mp.re(wr)
        if abs(f1(wv, rv)) < mp.mpf(10) ** -25 * (1 + abs(f0(wv, rv))):
            pole_hits += 1
            continue
        Gv = -f0(wv, rv) / f1(wv, rv)
        at_crit.append((float(rv), min(Gv - 1, Gv - rv ** 2)))
touch = [x for x in at_crit if x[1] > -mp.mpf(10) ** -40]
worst = max(x[1] for x in at_crit if x not in touch)
check("N=4: at the critical directions themselves only s = -1 reaches the box, and "
      "every other carrier there misses it by more than 0.3 (read to 60 digits; q(0) has only "
      "real roots at those directions, so no complex pair can be misread as a split double root)",
      [round(x[0], 12) for x in touch] == [-1.0] and worst < -0.3 and not im_complex,
      f"{len(at_crit)} carriers, {pole_hits} at a pole, closest miss {mp.nstr(worst, 6)}, "
      f"{len(im_complex)} complex roots")
Fm1 = sp.factor(F4.subs(hs_, -1))
Gm1 = sp.solve(P4.subs({hs_: -1, hw_: 1}), hG_)
check("N=4: at s = -1 the carrier is w* = 1, gbar^2 = 1 exactly, i.e. (0, 2, 0, 2) "
      "and its mirror (2, 0, 2, 0), up to scale",
      sp.roots(sp.Poly(Fm1, hw_)) == {0: 1, 1: 1} and Gm1 == [1], f"q(0) = {Fm1}, G = {Gm1}")
eps_ = sp.Symbol('e')
Fe = F4.subs(hs_, -1 - eps_)
br = [r for r in sp.solve(Fe, hw_) if sp.limit(r, eps_, 0) == 1][0]
Ge = -(P40 / P41).subs(hs_, -1 - eps_).subs(hw_, br)
m_s = sp.series(Ge - (1 + eps_) ** 2, eps_, 0, 3).removeO()
m_1 = sp.series(Ge - 1, eps_, 0, 3).removeO()
check("N=4: at (0,2,0,2) the carrier reaches the box of non-negative rates at a corner: with s = -1 - e the margin "
      "to the face G = d2^2 is -2e - 13e^2/4 (it crosses that face) and to G = d1^2 is -9e^2/4 "
      "(it is tangent to that one), so on each side one margin is negative",
      sp.expand(m_s + 2 * eps_ + sp.Rational(13, 4) * eps_ ** 2) == 0
      and sp.expand(m_1 + sp.Rational(9, 4) * eps_ ** 2) == 0, f"{m_s}; {m_1}")

# (b) N = 4, four arriving together: over C yes, at a real profile only at gbar = 0
Q4 = hb_core(cH[4]).subs({d1s: 1, d2s: hs_})
def hb_inventory(F, P, Q):
    """Factor the three-arrival conditions: Res_G(P, Q) into its factors, and for each
    one involving w, Res_w(F, .) into factors in s. Returns (factors of Res_G free of
    w but not of s, the monic linear factors in s, the higher-degree factors in s,
    the product of the Res_G factors of w-degree > 1)."""
    sonly, lin, big, wpart = [], set(), [], sp.Integer(1)
    r1 = sp.resultant(P, Q, hG_)
    assert r1 != 0, "Res_G(P, Q) vanishes identically"
    for f, _ in sp.factor_list(r1)[1]:
        if sp.degree(f, hw_) == 0:
            if sp.degree(f, hs_) > 0:
                sonly.append(f)
            continue
        if sp.degree(f, hw_) > 1:
            wpart *= f
        r2 = sp.resultant(F, f, hw_)
        assert r2 != 0, "Res_w(q(0), .) vanishes identically"
        for g_, _m in sp.factor_list(r2)[1]:
            dg = sp.degree(g_, hs_)
            if dg == 1:
                lin.add(sp.Poly(g_, hs_).monic().as_expr())
            elif dg > 1:
                big.append(sp.Poly(g_, hs_))
    return sonly, lin, big, sp.expand(wpart)


def hb_line_clear(F, P0, P1, Q, sv):
    """Exact: on the line s = sv no root of q(0) (J != 0, complex ones included) has
    P1 = 0 (so gbar^2 = -P0/P1 is defined at every one of them), and none carries the
    third coefficient's zero there."""
    Fl = hb_w_core(F.subs(hs_, sv))
    num = sp.numer(sp.together(Q.subs(hs_, sv).subs(hG_, -P0.subs(hs_, sv) / P1.subs(hs_, sv))))
    r1 = sp.resultant(Fl.as_expr(), P1.subs(hs_, sv), hw_)
    r2 = sp.resultant(Fl.as_expr(), sp.expand(num), hw_)
    return r1 != 0 and r2 != 0


sonly4, lin4, big4, R1w = hb_inventory(F4, P4, Q4)
Q40 = sp.expand(Q4.subs(hG_, 0))
cub = [b for b in big4 if b.degree() == 3]
f16 = [b for b in big4 if b.degree() == 16]
check("N=4: the three-arrival conditions leave exactly the lines s = 1, s = -1 and two "
      "irreducible factors, of degree 3 (5s^3 + 25s^2 + 39s + 3) and 16, and nothing free of w",
      not sonly4 and lin4 == {hs_ - 1, hs_ + 1} and sorted(b.degree() for b in big4) == [3, 16]
      and cub[0].monic() == sp.Poly(5 * hs_ ** 3 + 25 * hs_ ** 2 + 39 * hs_ + 3, hs_).monic(),
      f"lines {lin4}, degrees {sorted(b.degree() for b in big4)}")
cub, f16 = cub[0], f16[0]
r0 = sp.CRootOf(cub, 0)
K_ = sp.QQ.algebraic_field(r0)
gcd3 = (sp.Poly(F4.subs(hs_, r0), hw_, domain=K_)
        .gcd(sp.Poly(P40.subs(hs_, r0), hw_, domain=K_))
        .gcd(sp.Poly(Q40.subs(hs_, r0), hw_, domain=K_)))
p1_at = sp.Poly(P41.subs(hs_, r0), hw_, domain=K_).rem(gcd3)
R1all = sp.Integer(1)
for f_, _ in sp.factor_list(sp.resultant(P4, Q4, hG_))[1]:
    if sp.degree(f_, hw_) > 0 and sp.Poly(f_, hw_, hs_).as_expr() != hw_:
        R1all *= f_
w_unique = sp.Poly(F4.subs(hs_, r0), hw_, domain=K_).gcd(
    sp.Poly(sp.expand(R1all).subs(hs_, r0), hw_, domain=K_)).degree() == 1
check("N=4: the degree-16 factor has no real root, and at the one real root of the cubic "
      "q(0), P0 and Q0 share a root w* with P1 nonzero there, so gbar = 0: the other stratum; "
      "that w* is the only root of q(0) meeting the three-arrival condition there",
      f16.count_roots() == 0 and cub.count_roots() == 1 and gcd3.degree() == 1
      and not p1_at.is_zero and w_unique)
check("N=4: on the lines s = 1 and s = -1 no nonzero root of q(0), complex ones included, "
      "carries a third arrival, exactly (two resultants in w nonzero on each line)",
      hb_line_clear(F4, P40, P41, Q4, 1) and hb_line_clear(F4, P40, P41, Q4, -1))
# the degree-16 points exist over C: GF(p) chain (2, 3, 4, 5, 5), 4x4 beside 1x1
c16 = []
for p in sp.primerange(20011, 400000):
    if len(c16) >= 8:
        break
    if p % 4 != 1:
        continue
    fp = sp.Poly(f16.as_expr(), hs_, modulus=p)
    xp, base, e_ = sp.Poly(1, hs_, modulus=p), sp.Poly(hs_, hs_, modulus=p), p
    while e_:
        if e_ & 1:
            xp = (xp * base).rem(fp)
        base, e_ = (base * base).rem(fp), e_ >> 1
    lin = sp.gcd(xp - sp.Poly(hs_, hs_, modulus=p), fp)
    if lin.degree() < 1 or lin.degree() > 3:
        continue
    s0 = next(x for x in range(p) if lin.eval(x) % p == 0)
    cw = sp.gcd(sp.Poly(hb_w_core(F4.subs(hs_, s0)).as_expr(), hw_, modulus=p),
                sp.Poly(R1w.subs(hs_, s0), hw_, modulus=p))
    if cw.degree() != 1:
        continue
    w0 = int(-cw.monic().all_coeffs()[1]) % p
    b1 = int(P41.subs({hw_: w0, hs_: s0})) % p
    G0 = -int(P40.subs({hw_: w0, hs_: s0})) * pow(b1, p - 2, p) % p
    gv, Jv = hb_sqrt(G0, p), hb_sqrt(w0, p)
    if not gv or not Jv:
        continue
    c16 += [hb_chain_modp(4, [x % p for x in hb_profile(4, sg, [1, s0])], sj, p)
            for sg in (gv, p - gv) for sj in (Jv, p - Jv)]
check("N=4: the degree-16 carriers are 4x4 beside 1x1 over C, (2, 3, 4, 5, 5) mod two "
      "primes at both signs of g and J", len(c16) == 8 and set(c16) == {(2, 3, 4, 5, 5)},
      f"{sorted(set(c16))}")

# (c) N = 5: the 3x3 carriers reach strictly positive rates; the 4x4 exists there
c5 = dm_coeffs(5, [gs + d1s, gs + d2s, gs, gs - d2s, gs - d1s], True)
F5, P5, Q5 = [hb_core(c5[k]) for k in (2, 3, 4)]
check("N=5: q(0) free of gbar after its monomial, the next coefficient linear in gbar^2",
      sp.degree(F5, hG_) == 0 and sp.degree(P5, hG_) == 1)
P50 = sp.expand(P5.subs(hG_, 0))
P51 = sp.expand((P5 - P50) / hG_)
for dd in ((-1, 2), (-4, 1)):
    sub = {d1s: dd[0], d2s: dd[1]}
    rc = hb_real_carriers(F5.subs(sub), P50.subs(sub), P51.subs(sub), max(x * x for x in dd))
    pos = [x for x in rc if x[2] > 0]
    irr = hb_w_core(F5.subs(sub)).is_irreducible
    chains = hb_modp_carrier(5, F5.subs(sub), P50.subs(sub), P51.subs(sub), list(dd))
    check(f"N=5 offsets {dd}: a 3x3 carrier at strictly positive rates (J* = "
          f"{mp.nstr(mp.sqrt(mp.mpf(str(pos[0][0]))), 6) if pos else '-'}, gbar^2 = "
          f"{mp.nstr(mp.mpf(str(pos[0][1])), 6) if pos else '-'}); chain (2, 3, 4, 4) mod two "
          "primes at both signs of g, (2, 2) at J* + 1; q(0) irreducible there, so the "
          "reading covers the real carrier",
          irr and len(pos) == 1 and len(chains) == 4
          and all(c == ((2, 3, 4, 4), (2, 2)) for c in chains), f"{chains}")
F5s, P5s, Q5s = [e.subs({d1s: 1, d2s: hs_}) for e in (F5, P5, Q5)]
P5s0 = sp.expand(P5s.subs(hG_, 0))
P5s1 = sp.expand((P5s - P5s0) / hG_)
sonly5, lin5, big5, R1w5 = hb_inventory(F5s, P5s, Q5s)
check("N=5: the three-arrival conditions leave exactly the lines s = 0, s = 1, s = -1 and one "
      "irreducible factor of degree 118, and nothing free of w",
      not sonly5 and lin5 == {hs_, hs_ - 1, hs_ + 1} and [b.degree() for b in big5] == [118],
      f"lines {lin5}, degrees {[b.degree() for b in big5]}")
f118 = big5[0]
check("N=5: the degree-118 factor comes from the three-arrival factors of degree > 1 in w",
      sp.Poly(sp.resultant(hb_w_core(F5s).as_expr(), R1w5, hw_), hs_).rem(f118).is_zero)
mp.mp.dps = 60
fcw = [sp.lambdify(hs_, c, 'mpmath') for c in sp.Poly(F5s, hw_).all_coeffs()]
g0_, g1_ = sp.lambdify((hw_, hs_), P5s0, 'mpmath'), sp.lambdify((hw_, hs_), P5s1, 'mpmath')
q5 = sp.lambdify((hw_, hG_, hs_), Q5s, 'mpmath')
q5abs = sp.lambdify((hw_, hG_, hs_), sum(abs(c) * hw_ ** m[0] * hG_ ** m[1] * hs_ ** m[2]
                                         for m, c in sp.Poly(Q5s, hw_, hG_, hs_).terms()), 'mpmath')


def hb_rel(fn, fabs, w, G, s):
    return abs(fn(w, G, s)) / fabs(abs(w), abs(G), abs(s))


def hb_dir_branches(r, dps):
    """At the real direction r (a root of the degree-118 factor), every real positive
    root w of q(0) with its gbar^2 and the third coefficient's relative size there."""
    mp.mp.dps = dps
    rv = mp.mpf(str(sp.N(r, dps + 20)))
    out = []
    for wr in mp.polyroots([c(rv) for c in fcw], maxsteps=800, extraprec=4 * dps):
        if abs(mp.im(wr)) > mp.mpf(10) ** (-dps // 2) or mp.re(wr) <= 0:
            continue
        wv = mp.re(wr)
        Gv = -g0_(wv, rv) / g1_(wv, rv)
        out.append((hb_rel(q5, q5abs, wv, Gv, rv), wv, Gv, rv))
    return sorted(out)


# Which real root of q(0) is the carrier is read by a precision law, not a threshold:
# at the carrier the third coefficient is zero, so its computed relative size falls
# with the working precision (below 10^-(D-20) at D digits, at D = 60 and at D = 90);
# on every other branch it is a fixed nonzero number and does not move.
nonneg5, margins5, n_real, n_carrier, unstable = [], [], 0, 0, 0
for r in f118.real_roots():
    n_real += 1
    lo, hi = hb_dir_branches(r, 60), hb_dir_branches(r, 90)
    if len(lo) != len(hi):
        unstable += 1
        continue
    falls = [i for i in range(len(lo)) if lo[i][0] < mp.mpf(10) ** -40 and hi[i][0] < mp.mpf(10) ** -70]
    stays = [i for i in range(len(lo)) if i not in falls
             and abs(lo[i][0] - hi[i][0]) < mp.mpf(10) ** -20 * lo[i][0]]
    if len(falls) > 1 or len(falls) + len(stays) != len(lo):
        unstable += 1
        continue
    for i in falls:
        n_carrier += 1
        _, wv, Gv, rv = hi[i]
        mg = min(Gv - 1, Gv - rv ** 2)
        margins5.append(mg)
        if mg >= 0:
            nonneg5.append((rv, wv, Gv))
mp.mp.dps = 60
check("N=5: every real direction of the degree-118 factor read cleanly by the precision law, "
      "and exactly five of its real carriers at non-negative rates, every one clear of the "
      "box's boundary",
      unstable == 0 and len(nonneg5) == 5 and min(abs(x) for x in margins5) > 0.01,
      f"{n_real} real directions, {n_carrier} with a real carrier, {unstable} unclassified, "
      f"closest margin {mp.nstr(min(abs(x) for x in margins5), 4) if margins5 else '-'}; " +
      "; ".join(f"s={mp.nstr(a, 6)} J*={mp.nstr(mp.sqrt(b), 6)} gbar^2={mp.nstr(c, 6)}"
                for a, b, c in nonneg5))
gid5 = sp.gcd(sp.Poly(sp.resultant(F5s, P5s0, hw_), hs_), sp.Poly(sp.resultant(F5s, P5s1, hw_), hs_))
id5 = []
for r in gid5.real_roots():
    cg = sp.gcd(sp.gcd(sp.Poly(F5s.subs(hs_, r), hw_), sp.Poly(P5s0.subs(hs_, r), hw_)),
                sp.Poly(P5s1.subs(hs_, r), hw_))
    id5 += list(sp.roots(cg).keys()) if cg.degree() > 0 else []
check("N=5: in the directions s the next coefficient vanishes identically in gbar at a root of "
      "q(0) only at w = 0 (J = 0); the one such coupling with J != 0 is on d1 = 0, below",
      all(r.is_rational for r in gid5.real_roots()) and set(id5) <= {0},
      f"common roots {sorted(set(id5))}")
check("N=5: on the lines s = 0, 1, -1 no nonzero root of q(0), complex ones included, carries "
      "a third arrival, exactly (two resultants in w nonzero on each line)",
      all(hb_line_clear(F5s, P5s0, P5s1, Q5s, sv) for sv in (0, 1, -1)))
# the direction d1 = 0, the profiles (g, g+d, g, g-d, g): q(0) ~ (w - 1)(5w - 1)^2, and at the
# double root w = d^2/5 the next coefficient vanishes IDENTICALLY in gbar, so two eigenvalues
# arrive at every gbar; the kernel dimensions say they arrive separately, as two 2x2 blocks
F5d = sp.Poly(hb_core(sp.expand(c5[2].subs({d1s: 0, d2s: 1}))), hw_)
P5d = hb_core(sp.expand(c5[3].subs({d1s: 0, d2s: 1})))
Q5d = hb_core(sp.expand(c5[4].subs({d1s: 0, d2s: 1})))
G5d = sp.solve(P5d.subs(hw_, 1), hG_)
Q5d15 = sp.factor(Q5d.subs(hw_, sp.Rational(1, 5)))
okd = F5d.rem(sp.Poly((hw_ - 1) * (5 * hw_ - 1) ** 2, hw_)).is_zero and F5d.degree() == 3
okd &= G5d == [sp.Rational(21, 80)] and Q5d.subs({hw_: 1, hG_: G5d[0]}) != 0
okd &= sp.expand(P5d.subs(hw_, sp.Rational(1, 5))) == 0
okd &= set(sp.solve(Q5d15, hG_)) == {sp.Rational(1, 16), sp.Rational(1, 80)}
check("N=5, d1 = 0: q(0) ~ (w - 1)(5w - 1)^2 after its monomial; at w = 1 one gbar^2 (21/80) and the next "
      "coefficient nonzero there; at the double root w = 1/5 the next coefficient vanishes "
      "identically in gbar, and the one after only at gbar^2 = 1/16, 1/80 (both below d^2 = 1: "
      "gain)", okd, f"c4 at w = 1/5: {Q5d15}")
KQ5 = sp.QQ.algebraic_field(sp.sqrt(5), sp.I)


def hb_exact_chain(N, gl, J, K, kmax=7):
    h, n = se_h_frac(N), N * N
    gb = sum(gl) / N
    rows = [[sp.Integer(0)] * n for _ in range(n)]
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c]:
                    rows[r][c * N + b] += -sp.I * J * sp.Rational(h[a][c])
                if h[c][b]:
                    rows[r][a * N + c] += sp.I * J * sp.Rational(h[c][b])
            if a != b:
                rows[r][r] += -2 * (gl[a] + gl[b])
            rows[r][r] += 4 * gb
    M = DomainMatrix.from_list_sympy(n, n, rows).convert_to(K)
    P, out = M, []
    for _ in range(kmax):
        out.append(n - P.rank())
        if len(out) > 1 and out[-1] == out[-2]:
            return tuple(out)
        P = P * M
    raise AssertionError(f"no plateau by power {kmax}: {out}")


g80 = sp.sqrt(5) / 20                      # gbar^2 = 1/80
chd = {g: hb_exact_chain(5, [g, g + 1, g, g - 1, g], 1 / sp.sqrt(5), KQ5)
       for g in (sp.Integer(1), sp.Integer(3), sp.Rational(1, 4), g80)}
check("N=5, d1 = 0, J* = d/sqrt(5), exact over Q(sqrt5, i): two 2x2 blocks, (2, 4, 4), on "
      "(1, 2, 1, 0, 1), the mirror of Section 9's (1, 0, 1, 2, 1), and on (3, 4, 3, 2, 3); a 3x3 "
      "beside a 2x2, (2, 4, 5, 5), at both gain values gbar^2 = 1/16 and 1/80",
      chd[1] == (2, 4, 4) and chd[3] == (2, 4, 4) and chd[sp.Rational(1, 4)] == (2, 4, 5, 5)
      and chd[g80] == (2, 4, 5, 5), f"{chd}")
c118 = []
for p in sp.primerange(20011, 400000):
    if len(c118) >= 8:
        break
    if p % 4 != 1:
        continue
    fp = sp.Poly(f118.as_expr(), hs_, modulus=p)
    xp, base, e_ = sp.Poly(1, hs_, modulus=p), sp.Poly(hs_, hs_, modulus=p), p
    while e_:
        if e_ & 1:
            xp = (xp * base).rem(fp)
        base, e_ = (base * base).rem(fp), e_ >> 1
    lin = sp.gcd(xp - sp.Poly(hs_, hs_, modulus=p), fp)
    if lin.degree() < 1 or lin.degree() > 3:
        continue
    s0 = next(x for x in range(p) if lin.eval(x) % p == 0)
    cw = sp.gcd(sp.Poly(hb_w_core(F5s.subs(hs_, s0)).as_expr(), hw_, modulus=p),
                sp.Poly(R1w5.subs(hs_, s0), hw_, modulus=p))
    if cw.degree() != 1:
        continue
    w0 = int(-cw.monic().all_coeffs()[1]) % p
    b1 = int(P5s1.subs({hw_: w0, hs_: s0})) % p
    G0 = -int(P5s0.subs({hw_: w0, hs_: s0})) * pow(b1, p - 2, p) % p
    gv, Jv = hb_sqrt(G0, p), hb_sqrt(w0, p)
    if not gv or not Jv:
        continue
    c118 += [hb_chain_modp(5, [x % p for x in hb_profile(5, sg, [1, s0])], sj, p)
             for sg in (gv, p - gv) for sj in (Jv, p - Jv)]
check("N=5: every degree-118 carrier, the five above among them (one Galois orbit), is "
      "4x4 beside 1x1: (2, 3, 4, 5, 5) mod two primes at both signs of g and J",
      len(c118) == 8 and set(c118) == {(2, 3, 4, 5, 5)}, f"{sorted(set(c118))}")

# (d) N = 6: a 3x3 at strictly positive rates on the offsets (-4, 3, 6)
d6 = (-4, 3, 6)
c6 = dm_coeffs(6, hb_profile(6, gs, list(d6)), True)
F6, P6 = hb_core(c6[3]), hb_core(c6[4])
P60 = sp.expand(P6.subs(hG_, 0))
P61 = sp.expand((P6 - P60) / hG_)
rc6 = [x for x in hb_real_carriers(F6, P60, P61, 36) if x[2] > 0]
ch6 = hb_modp_carrier(6, F6, P60, P61, list(d6))
irr6 = hb_w_core(F6).is_irreducible
check("N=6 offsets (-4, 3, 6): a 3x3 carrier at strictly positive rates (J* = "
      f"{mp.nstr(mp.sqrt(mp.mpf(str(rc6[0][0]))), 6) if rc6 else '-'}); chain (3, 4, 5, 5) "
      "mod two primes at both signs of g, (3, 3) at J* + 1; q(0) irreducible there",
      irr6 and sp.degree(F6, hG_) == 0 and sp.degree(P6, hG_) == 1 and len(rc6) == 1
      and len(ch6) == 4
      and all(c == ((3, 4, 5, 5), (3, 3)) for c in ch6), f"{ch6}")

# (e) N = 6, 7: five arriving together at strictly positive rates. The carriers were
#     located by simulations/heisenberg_frozen_root_blocks.py (symbolic coefficients
#     and a Newton search, hours at N = 7), refined by its `refine` mode and stored to
#     140 digits; the coefficient tables it computed are committed beside it. The gate
#     checks that the stored points solve the stored tables, that the tables have the
#     structure of the count, and reads the chain by the precision law.
HB_POINTS = {
    "N6a": (6,
        ("1.27975329654571511558272608444105493539939476130642961447146611668971"
        "3658791804647423039524283818855872834860914310611220014312798975766556"
        "7"),
        ("8.63175704247131542919051300238428623423784856317950930246711014292959"
        "5488827813698228283538950340971617768952149220398117440740741728687557"
        "4"),
        ("-0.3469844510333006338011841497000291183952341811132877357719565325043"
        "3198024426201835725666104956706843356570419337407400844602365749426048"
        "903"),
        ("-1.6932088487219413311249449910577111115768682774428012536166717511946"
        "7979974626371072417450640347549028964781643630913653857021407160764318"
        "08")),
    "N6b": (6,
        ("1.31131145007041862291891024213529419449379812335811090009604928222926"
        "4055305603419226722548950176786532871069372454251192732436972345287343"
        "3"),
        ("7.24188466309550013277401940321528568658287349520785567423219012159576"
        "1827222391008565097410790275891294247601186512803255244441404350077250"
        "3"),
        ("-0.3606731026872690540619512722519865381548183344605534995850240929837"
        "4970654670469115631640796384452857527621905658397576942641171650785090"
        "392"),
        ("-1.6965664528958338692185493602681283548273838307012855250474007873237"
        "5671429065307556265889670926441094995227006046317937553794222308809511"
        "08")),
    "N6c": (6,
        ("0.73934442030948033618972031964346087010175003355627244142670777737070"
        "3665643139945035884633856475762513417716100474587385243099021235760173"
        "91"),
        ("2.24743014854937620839578874112052516618133351841885637942630412211457"
        "3506488140816638183296787507126487042859694763367604636090477333390146"
        "2"),
        ("-0.7263746200006611982427763008200361126288376512430075731467251653993"
        "3017624202802466079262994836054630144127385676978213502673730013734988"
        "841"),
        ("0.88121134183457488767209006830039117473353682684718810803578557807912"
        "6592556732518921049695371111837591235994343546144591980634172463993698"
        "81")),
    "N6d": (6,
        ("0.75140343300006091796846526541109600494908076318692439985288379398274"
        "3211647121170475038230966868527539359441439269484588765062765268468759"
        "34"),
        ("2.54127426459737670826041343808637609800749563791854613198616104134579"
        "9857422272239470528938225616267070546427919100704081320295724634611369"
        "3"),
        ("-0.7381879346280414151793168776722866934770702513706876212821321872836"
        "6523076546193355346666078570444939184417962883148867354467805077754554"
        "111"),
        ("0.88858139586308333756302370426132018799717489866700361605081038257345"
        "9086184063771314982455148364822580969914339227944566426505516166662462"
        "01")),
    "N7a": (7,
        ("1.84378430370246451718122737062773362025397093999460276163140003711440"
        "9845408168964169055957513423883248058889144275731313377852167381058410"
        "3"),
        ("1.88384218089242402522508742475303426794356286749078788970672755662332"
        "3496918740013504579909314393655166354496473043225158459259623752947136"
        "1"),
        ("-0.0285108517400620911314376657688142451999342646096086466243335803959"
        "7505548634269906791561660704312187530752175200743616763769439361583541"
        "302"),
        ("-0.7289138561862151685237734012715924883300610148528188785392988134104"
        "6149575571893196033428520325898795208722691063396766424049603172570601"
        "019")),
    "N7b": (7,
        ("0.44523942711560093601587992969986414626750880678320574140843679843752"
        "0551376763279538405131084997816928945463642173175683866444008504556020"
        "93"),
        ("3.84640041903373713034111886182363939209670925153517984206232090742412"
        "9073378054730213663023125525821061697248556188064978305423744316263955"
        "1"),
        ("-1.1688627617594294085798742343798460023871177057050626553855959542524"
        "9601386894851078849577929672588856648252721146545244904166828051572583"
        "53"),
        ("1.26416510682306609046587368289646288206113407606789151173442508267269"
        "3133690554460866213730248162433885424147196019263647405231653839265521"
        "6")),
}


def hb_mp_block(N, J, gl):
    h, n = se_h_frac(N), N * N
    M = mp.matrix(n, n)
    gb = sum(gl) / N
    for a in range(N):
        for b in range(N):
            r = a * N + b
            for c in range(N):
                if h[a][c]:
                    M[r, c * N + b] += -1j * J * int(h[a][c])
                if h[c][b]:
                    M[r, a * N + c] += 1j * J * int(h[c][b])
            if a != b:
                M[r, r] += -2 * (gl[a] + gl[b])
            M[r, r] += 4 * gb
    return M


def hb_precision_chain(key, dps_list=(60, 120), kmax=None):
    N, w_, G_, s1_, s2_ = HB_POINTS[key]
    reads = []
    for dps in dps_list:
        mp.mp.dps = dps
        g, J = mp.sqrt(mp.mpf(G_)), mp.sqrt(mp.mpf(w_))
        gl = hb_profile(N, g, [mp.mpf(1), mp.mpf(s1_), mp.mpf(s2_)])
        M = hb_mp_block(N, J, gl)
        P, per = M, []
        for _ in range(kmax):
            per.append(sorted(abs(x) for x in mp.svd_c(P, compute_uv=False)))
            P = P * M
        reads.append((dps, gl, per))
    return reads


import json  # noqa: E402
import os  # noqa: E402

HB_TABLES = {}
for N_ in (6, 7):
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results",
                           "heisenberg_frozen_root_blocks", f"coeffs_N{N_}.json")) as fh:
        HB_TABLES[N_] = [{tuple(k): v for k, v in t} for t in json.load(fh)]
okt = True
for N_, T in HB_TABLES.items():
    okt &= max(k[1] for k in T[0]) == 0 and max(k[1] for k in T[1]) == 1
check("N=6, 7 (the stored coefficient tables): q(0) free of gbar after its monomial, the "
      "next coefficient of degree one in gbar^2", okt)


def hb_table_vs_matrix(N, T, p=1000003, seed=19):
    """The stored tables against the corner block itself, mod p: at random integer
    points the characteristic polynomial's coefficients c_m .. c_(2m+1) must equal the
    table values times the stripped monomial z^a g^b. So the ratio must not move with
    the offsets, and must be a pure power of g and of z (three values in geometric
    progression: r(x) r(4x) = r(2x)^2), which a table off by any factor fails."""
    rng = random.Random(seed)
    m, h = N // 2, se_h_frac(N)

    def coeffs(z, g, d):
        gl = [g + x for x in [1] + d] + ([g] if N % 2 else []) + [g - x for x in reversed([1] + d)]
        n = N * N
        rows = [[0] * n for _ in range(n)]
        for a in range(N):
            for b in range(N):
                r = a * N + b
                for c in range(N):
                    if h[a][c]:
                        rows[r][c * N + b] += z * int(h[a][c])
                    if h[c][b]:
                        rows[r][a * N + c] -= z * int(h[c][b])
                if a != b:
                    rows[r][r] += -2 * (gl[a] + gl[b])
                rows[r][r] += 4 * g
        K = sp.GF(p)
        cp = DomainMatrix([[K(x) for x in row] for row in rows], (n, n), K).charpoly()[::-1]
        return [int(cp[k]) % p for k in range(m, 2 * m + 2)]

    def table(z, g, d):
        w, G = (-z * z) % p, (g * g) % p
        x = [w, G] + [v % p for v in d]
        return [sum(c * pow(x[0], k[0], p) * pow(x[1], k[1], p)
                    * (pow(x[2], k[2], p) if len(k) > 2 else 1) * (pow(x[3], k[3], p) if len(k) > 3 else 1)
                    for k, c in t.items()) % p for t in T]

    def ratio(z, g, d):
        a, b = coeffs(z, g, d), table(z, g, d)
        assert all(x != 0 for x in b), "table value zero mod p at a random point"
        return [x * pow(y, p - 2, p) % p for x, y in zip(a, b)]

    z0, g0 = rng.randint(2, 99), rng.randint(2, 99)
    ds = [[rng.randint(2, 99) for _ in range(m - 1)] for _ in range(2)]
    same_d = ratio(z0, g0, ds[0]) == ratio(z0, g0, ds[1])
    r1, r2, r4 = ratio(z0, g0, ds[0]), ratio(z0, 2 * g0, ds[0]), ratio(z0, 4 * g0, ds[0])
    power_g = all(a * c % p == b * b % p for a, b, c in zip(r1, r2, r4))
    q1, q2, q4 = ratio(z0, g0, ds[0]), ratio(2 * z0, g0, ds[0]), ratio(4 * z0, g0, ds[0])
    power_z = all(a * c % p == b * b % p for a, b, c in zip(q1, q2, q4))
    return same_d and power_g and power_z


check("N=6, 7: the stored tables are the corner block's characteristic polynomial up to the "
      "stripped monomial, mod p at random points (the ratio to the block's coefficients is "
      "independent of the offsets and a pure power of g and of z)", all(hb_table_vs_matrix(N_, T) for N_, T in HB_TABLES.items()))


def hb_table_grad_rows(T, x):
    """Gradient of one stored coefficient at x, divided by the coefficient's term size."""
    mag = mp.fsum(abs(mp.mpf(c)) * mp.fprod(abs(x[j]) ** e for j, e in enumerate(k)) for k, c in T.items())
    g_ = []
    for j in range(len(x)):
        g_.append(mp.fsum(mp.mpf(c) * k[j] * mp.fprod(x[i] ** (e - (1 if i == j else 0))
                                                          for i, e in enumerate(k))
                          for k, c in T.items() if k[j] > 0) / mag)
    return g_


def hb_table_rel(T, x):
    """Relative size of one stored coefficient at x = (w, G, s2, s3)."""
    val = mp.fsum(mp.mpf(c) * mp.fprod(x[j] ** e for j, e in enumerate(k)) for k, c in T.items())
    mag = mp.fsum(abs(mp.mpf(c)) * mp.fprod(abs(x[j]) ** e for j, e in enumerate(k))
                  for k, c in T.items())
    return abs(val) / mag


for key, want in (("N6a", (3, 4, 5, 6, 7, 7)), ("N6b", (3, 4, 5, 6, 7, 7)),
                  ("N6c", (3, 4, 5, 6, 7, 7)), ("N6d", (3, 4, 5, 6, 7, 7)),
                  ("N7a", (3, 4, 5, 6, 7, 7)), ("N7b", (3, 4, 5, 6, 7, 7))):
    N_, w_, G_, s1_, s2_ = HB_POINTS[key]
    mp.mp.dps = 140
    x = [mp.mpf(w_), mp.mpf(G_), mp.mpf(s1_), mp.mpf(s2_)]
    res = max(hb_table_rel(T, x) for T in HB_TABLES[N_][:N_ // 2 + 1])
    # isolated: the normalized Jacobian of the square system is nonsingular there. A root
    # on a curve would read its smallest singular value at the point's accuracy, 10^-140;
    # a simple root reads a fixed number, far above the 10^-60 that separates the two.
    jac = mp.matrix([hb_table_grad_rows(T, x) for T in HB_TABLES[N_][:N_ // 2 + 1]])
    jac_min = min(abs(v) for v in mp.svd_r(jac, compute_uv=False))
    nxt = hb_table_rel(HB_TABLES[N_][N_ // 2 + 1], x)
    mp.mp.dps = 100          # the next coefficient again at the point rounded to 100 digits:
    nxt_lo = hb_table_rel(HB_TABLES[N_][N_ // 2 + 1], [mp.mpf(str(v)) for v in (w_, G_, s1_, s2_)])
    mp.mp.dps = 140          # a true zero would fall with the precision, a value stays put
    nxt_law = abs(nxt - nxt_lo) < mp.mpf(10) ** -60 * nxt
    (d_lo, gl, lo), (d_hi, _, hi) = hb_precision_chain(key, kmax=len(want))
    ok = min(gl) > 0 and res < mp.mpf(10) ** -120 and nxt_law and jac_min > mp.mpf(10) ** -60
    for k, n0 in enumerate(want):
        z_lo, z_hi = lo[k][:n0], hi[k][:n0]
        ok &= max(z_lo) < mp.mpf(10) ** (-d_lo + 15) and max(z_hi) < mp.mpf(10) ** (-d_hi + 15)
        ok &= max(z_hi) < mp.mpf(10) ** -(d_hi - d_lo - 10) * min(z_lo)
        ok &= all(abs(a - b) < mp.mpf(10) ** -40 * b for a, b in zip(lo[k][n0:], hi[k][n0:]))
    check(f"N={N_} {key}: an isolated root (smallest singular value of the normalized Jacobian "
          f"{mp.nstr(jac_min, 3)}); the stored point solves the stored tables (relative residual "
          f"{mp.nstr(res, 3)}, the next coefficient at relative size {mp.nstr(nxt, 3)}, the same "
          f"to sixty digits at 100 and at 140 digits); rates all "
          f"positive (min {mp.nstr(min(gl), 4)}); chain {want}, a 5x5 beside two 1x1, by the "
          f"precision law: at {d_hi} digits every zero singular value of Mtilde^k lies below "
          f"10^-{d_hi - 15} and at least {d_hi - d_lo - 10} orders below the smallest zero at "
          f"{d_lo} digits, and every other one stays put to forty digits", ok,
          f"smallest nonzero {mp.nstr(min(lo[k][n0] for k, n0 in enumerate(want)), 4)}")

# ---------- G20: a real nilpotent m at every N computed (XY chain) ----------
# Proof doc Section 9.2. With the similarity S m S^-1, S = diag(i^a), and d = delta / J, m / (-2J) is
# the real tridiagonal matrix with diagonal d, superdiagonal +1 and subdiagonal -1, so
# its characteristic polynomial is the continuant p_k = (x - d_k) p_(k-1) + p_(k-2).
# On the locus d is odd under the reflection, the odd coefficients vanish, and m is
# nilpotent iff the floor(N/2) even coefficients do: a square system F(u) = 0 in the
# floor(N/2) free entries u of d. Each real root is certified by the Krawczyk test on
# a REAL box: K(X) inside the interior of X proves exactly one root in X, and a root in
# a real box is real. The seeds are the 17-digit readings printed by
# simulations/spectral/xy_nilpotent_single_particle.py; the certificate does not trust them.
print()
print("G20 a real nilpotent m at every N computed: the XY bound 2N - 3 reached")


def nm_dual_F(u, N, one, zero):
    """Even coefficients c_(N-2k), k = 1..floor(N/2), of the continuant with their
    gradients in u (forward mode), in whatever arithmetic one/zero carry."""
    h = N // 2
    d = []
    for a in range(N):
        if a < h:
            d.append((u[a], [one if j == a else zero for j in range(h)]))
        elif a >= N - h:
            b = N - 1 - a
            d.append((-u[b], [-one if j == b else zero for j in range(h)]))
        else:
            d.append((zero, [zero] * h))

    def times_x_minus(p, dk):
        out = [(zero, [zero] * h) for _ in range(len(p) + 1)]
        dv, dg = dk
        for i, (v, g) in enumerate(p):
            ov, og = out[i + 1]
            out[i + 1] = (ov + v, [a + b for a, b in zip(og, g)])
            ov, og = out[i]
            out[i] = (ov - dv * v, [a - (dv * b + v * c) for a, b, c in zip(og, g, dg)])
        return out

    p0 = [(one, [zero] * h)]
    p1 = times_x_minus(p0, d[0])
    for k in range(1, N):
        p2 = times_x_minus(p1, d[k])
        for i, (v, g) in enumerate(p0):
            ov, og = p2[i]
            p2[i] = (ov + v, [a + b for a, b in zip(og, g)])
        p0, p1 = p1, p2
    rows = [p1[N - 2 * k] for k in range(1, h + 1)]
    return [r[0] for r in rows], [r[1] for r in rows]


def nm_refine(u, N):
    x = mp.matrix([mp.mpf(t) for t in u])
    for _ in range(80):
        F, Jm = nm_dual_F(list(x), N, mp.mpf(1), mp.mpf(0))
        dx = mp.lu_solve(mp.matrix(Jm), -mp.matrix(F))
        x = x + dx
        if max(abs(t) for t in dx) < mp.mpf(10) ** -(mp.mp.dps - 5):
            break
    return [x[i] for i in range(N // 2)]


def nm_krawczyk(y, N, r):
    """True iff K(X) lies in the interior of the real box X = y + [-r, r]^h."""
    h, iv = N // 2, mp.iv
    iv.dps = mp.mp.dps
    _, Jy = nm_dual_F(y, N, mp.mpf(1), mp.mpf(0))
    Y = mp.matrix(Jy) ** -1
    X = [iv.mpf([t - r, t + r]) for t in y]
    yi = [iv.mpf(t) for t in y]
    Fy, _ = nm_dual_F(yi, N, iv.mpf(1), iv.mpf(0))
    _, JX = nm_dual_F(X, N, iv.mpf(1), iv.mpf(0))
    for i in range(h):
        s = yi[i] - sum(iv.mpf(Y[i, j]) * Fy[j] for j in range(h))
        for k in range(h):
            Mik = iv.mpf(1 if i == k else 0) - sum(iv.mpf(Y[i, j]) * JX[j][k] for j in range(h))
            s += Mik * (X[k] - yi[k])
        if not (s.a > X[i].a and s.b < X[i].b):
            return False
    return True


# (a) the integer point at N = 6: d = (0, -2, 1, -1, 2, 0), i.e. the profile
#     (3, 1, 4, 2, 5, 3) at J = 1, every rate positive. m is nilpotent exactly, and
#     the whole corner block carries the Clebsch-Gordan image of one 6x6 Jordan
#     block, 9 + 5 + 1, read as exact kernel dimensions over Q
gl6 = [3, 1, 4, 2, 5, 3]
fz, _ = nm_dual_F([Fraction(0), Fraction(-2), Fraction(1)], 6, Fraction(1), Fraction(0))
mr6 = sp.Matrix(6, 6, lambda a, b: sp.I ** (a - b) * (-sp.I) * int(us_h(6, False)[a][b])
                - (2 * (gl6[a] - 3) if a == b else 0)).applyfunc(sp.expand)
cp6 = mr6.charpoly(lamq).all_coeffs()
blocks6 = ff_cg_blocks({sp.Integer(0): 6})
got6 = ff_exact_kdims(ff_block_real(6, gl6, sp.Integer(1), False), sp.QQ, 12)
check("N=6 integer point, profile (3,1,4,2,5,3) at J = 1: the continuant's even "
      "coefficients vanish exactly, m's characteristic polynomial is lamq^6, m has rank 5 "
      f"(one 6x6 block), and the root blocks {blocks6} = 9 + 5 + 1 predict the exact kernel "
      "dimensions of the whole 36x36 corner block",
      all(c == 0 for c in fz) and cp6[1:] == [0] * 6 and mr6.rank() == 5
      and blocks6 == [9, 5, 1] and got6 == ff_kdims(blocks6, 12), f"exact {got6}")

# (b) the continuant is the repo's m. Symbolically (N = 3..8, locus offsets and J as
#     symbols): det(lamq - m) = (-2J)^N p_N(lamq / (-2J)) with d = delta / J, for m in
#     the real form S m S^-1 (S = diag(i^a)) that G18's point loop also builds
Js_ = sp.symbols('Js', positive=True)
for N in range(3, 9):
    ds = sp.symbols(f'dl0:{N // 2}')
    delta = list(ds) + ([0] if N % 2 else []) + [-v for v in ds[::-1]]
    hN = us_h(N, False)
    mr = sp.Matrix(N, N, lambda a, b: sp.I ** (a - b) * (-sp.I) * Js_ * int(hN[a][b])
                   - (2 * delta[a] if a == b else 0)).applyfunc(sp.expand)
    xs = sp.symbols('xs')
    p0, p1 = sp.Integer(1), xs - delta[0] / Js_
    for k in range(1, N):
        p0, p1 = p1, sp.expand((xs - delta[k] / Js_) * p1 + p0)
    lhs = mr.charpoly(lamq).as_expr()
    rhs = sp.expand((-2 * Js_) ** N * p1.subs(xs, lamq / (-2 * Js_)))
    check(f"N={N}: det(lamq - m) = (-2J)^N p_N(lamq/(-2J)), d = delta/J, symbolically",
          sp.expand(lhs - rhs) == 0)
mp.mp.dps = 60

# (c) one certified real root at every N = 3..12, and the test can fail: the same
#     box shifted by 10^-10 (so it misses the root) must NOT pass
nm_seeds = {   # the producer's root of smallest max |d| at each N (its default run), up to u -> -u
    3: [1.414213562373095],
    4: [-1.6837715645655842, -0.40609520849225078],
    5: [1.1903279467148671, -1.6072085674452985],
    6: [1.5698567357638494, -0.24832800781681067, -1.5728582357321989],
    7: [1.8974278371968602, 0.35403836458127152, -1.5081195042287146],
    8: [1.3242535297328337, -1.5674114490892377, -0.34651314949142, 1.6338612473168105],
    9: [-0.16444703273443537, -1.7472043766481359, 1.6676122352629576, -1.4626357962417441],
    10: [1.2127165831295981, -1.8101009107496761, -0.66269385953580267, 0.96699091860197163,
         -1.6966492253204616],
    11: [-1.4065523730640575, 1.5070920538315159, 0.50763430202435205, -1.6938523915102848,
         1.6197084473104749],
    12: [0.2759154120328581, 1.5973439098712927, -1.7804236550145448, 1.4603367494937871,
         0.13554519266862754, -1.7468539740020697],
}
r_box = mp.mpf(10) ** -30
for N, seed in nm_seeds.items():
    y = nm_refine(seed, N)
    ok = nm_krawczyk(y, N, r_box)
    miss = nm_krawczyk([y[0] + mp.mpf(10) ** -10] + y[1:], N, r_box)
    check(f"N={N}: Krawczyk on a real box of radius 10^-30 proves exactly one real root, "
          f"so a real profile makes m nilpotent (max |d| = {mp.nstr(max(abs(t) for t in y), 5)}; "
          "rates non-negative at gbar >= |J| max |d|); the box shifted by 10^-10 fails",
          ok and not miss)

# (d) symbolically (N = 3..8): the routine the certificates use is the continuant,
#     values and gradients; F is even, F(-u) = F(u) (the mirrored profile), so the
#     roots come in pairs; and the leading part of the k-th equation, of degree 2k,
#     is (-1)^k e_k(u_1^2, ..., u_h^2). That part vanishes only at u = 0, so F is
#     homotopic to it without zeros on a large sphere, and its first component is
#     -sum u_l^2 <= 0, so it misses a half-space: the Brouwer degree of F is 0 at
#     every N (the argument is Section 12's; the identity is what is checked)
for N in range(3, 9):
    h = N // 2
    us = sp.symbols(f'u0:{h}')
    Fp, Gp = nm_dual_F(list(us), N, sp.Integer(1), sp.Integer(0))
    Fm, _ = nm_dual_F([-v for v in us], N, sp.Integer(1), sp.Integer(0))
    dfull = list(us) + ([0] if N % 2 else []) + [-v for v in us[::-1]]
    xs = sp.symbols('xs')
    p0, p1 = sp.Integer(1), xs - dfull[0]
    for k in range(1, N):
        p0, p1 = p1, sp.expand((xs - dfull[k]) * p1 + p0)
    cont = [sp.Poly(p1, xs).coeff_monomial(xs ** (N - 2 * k)) for k in range(1, h + 1)]
    same = all(sp.expand(a - b) == 0 for a, b in zip(Fp, cont)) and all(
        sp.expand(Gp[k][j] - sp.diff(cont[k], us[j])) == 0 for k in range(h) for j in range(h))
    even = all(sp.expand(a - b) == 0 for a, b in zip(Fp, Fm))
    lam_ = sp.symbols('lam_')
    lead = True
    for k in range(1, h + 1):
        top = sp.Poly(sp.expand(Fp[k - 1].subs({v: lam_ * v for v in us})), lam_).coeff_monomial(lam_ ** (2 * k))
        ek = sp.Poly(sp.prod([1 + v**2 * xs for v in us]), xs).coeff_monomial(xs ** k)
        lead &= sp.expand(top - (-1) ** k * ek) == 0
    check(f"N={N}: the certificates' F is the continuant (values and gradients); "
          "F(-u) = F(u); leading parts (-1)^k e_k(u^2) (the degree-0 argument of Section 12)", same and even and lead)

# ---------- verdict ----------

print()
if FAILURES:
    print(f"R90 frozen divisor gate: {len(FAILURES)} FAILURE(S): {FAILURES}")
    sys.exit(1)
print("R90 frozen divisor gate: ALL GREEN")
