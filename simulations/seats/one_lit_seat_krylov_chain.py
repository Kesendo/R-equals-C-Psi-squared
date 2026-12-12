#!/usr/bin/env python3
"""
One lit seat: the light sees the seat's Krylov chain
=====================================================
XY chain H = sum_b (J_b/2)(X_b X_(b+1) + Y_b Y_(b+1)), real couplings, Z light
of rate gamma on ONE seat B only; sigma = gamma, and the palindrome's centre
line is Re(lambda) = -gamma. Companion of one_lit_seat_centre_line.py (the
half-sum in the pinned blocks); this script reads the whole spectrum.

What is derived (experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md):
  (A) A one-body mode of h with a node at B (a blind mode, F157) has its
      creation operator commuting with n_B and is an eigenmode of H, so its
      occupation on the ket and on the bra is conserved by L. With blind such
      modes, L is 4^blind copies of the generator of the modes that reach B,
      each copy shifted by a real frequency only. Those m = N - blind modes form a
      chain in the Lanczos basis started at e_B (zero diagonal on a bipartite
      chain), lit at its first site. So the centre-line count of the chain is
      4^blind times the centre-line count of that m-site Krylov chain.
  (B) In the Krylov chain at even m (no blind mode there) the half-sum puts 2^(m/2)
      modes exactly on the line in each of the four pinned blocks with index
      m/2 (one_lit_seat_centre_line.py), while no pair has broken. Those
      blocks are the one component (m/4, m/4) of F142's two ladders, which
      commute with L at any rate profile (PROOF_FROZEN_BAND_SO4 Lemmas 2.1 to
      2.3) and give a component one spectrum in every block it meets, here
      (m/2 + 1)^2 blocks: 2^(m/2)*(m/2 + 1)^2 line modes in the Krylov chain,
      4^blind times that in the chain.

GATES (exact arithmetic):
  K1  Lanczos from e_B over the rationals (squared couplings exact): the
      diagonal vanishes exactly and the length m equals N - (gcd(B+1, N+1) - 1)
      on the uniform chain N = 3..9, and the length equals the exact Krylov rank
      on random rational couplings at N = 4..6.
  K2  The two ladders commute with L at one lit seat, block by block, exactly
      (integer inputs, every entry a small integer): uniform and random integer
      couplings, N = 3..5, every seat; and, the commutator being linear in each
      coupling and in the rate, with each unit bond alone and with the light
      alone at each seat, which makes it zero at every real coupling profile and
      rate at those N. The ladders commute with each other ([Phi, S+] and
      [Phi, S-] in integers), and the Cartan relations [Phi, Phi^dag] = p + q - N
      and [S+, S-] = p - q hold exactly. The Cartan relations see the
      normalisation; both they and the mutual commutation see a sign dropped on
      one side only; the signs as such and the stagger are seen only by the
      commutators with L.
  K3  The light as a Lie algebra: the light at every time, i*P_B(t), generates
      all of u(m) on the seat's Krylov space, exactly (the real dimension of the
      algebra, closed under commutators over the rationals, is m^2), on the
      uniform chain N = 3..6 at every seat and on three more settings (rational
      couplings without a field; the uniform chain with fields; rational
      couplings with a field). This is the premise of the page's count at rate 0:
      a mode with Re(lambda) = 0 commutes with Z_B at every time, hence with that
      algebra, hence is a function of the particle number of the Krylov modes.
  RED A ZZ term J*ZZ per bond through the same builder must break both
      ladders; a Z field on one site must keep Phi and break S+ (Lemma 2.2
      against Lemma 2.3).
READS (double precision, a mode counted on the line when |Re(lambda) + gamma| <
1e-9*max(1, gamma); the run prints the window, the largest deviation counted and
the smallest deviation of any other mode, over every R1 count):
  R1  The chain's centre-line count against 4^b times the Krylov chain's,
      uniform chain N = 3..6 at every seat (N = 7, seats 0 to 3, with --full),
      gamma in {0.1, 0.3, 0.7}, random rational couplings at N = 4, 5, 6, the
      chain 3, 4, 5, 4 at seat 1, and the asymmetric chain 1, 2, 3 at its two
      ends (where the site order matters). A DIFFER here is listed at the end as
      a read mismatch, beside the gates' verdict.
  R2  The Krylov chains' line modes by component (j_eta, j_spin): which
      components hold them, the derived 2^(m/2) per block in (m/4, m/4), and
      the smallest distance in the complex plane from a mode on the line to
      any other eigenvalue of its component piece (the fold keeps a simple
      eigenvalue on the line; it leaves only by meeting another).
  R3  At odd m the Krylov chain's line count at the three rates.
  R4  Crossings at isolated rates: the seat 2 of five (m = 3) at gamma = 1,
      where a one-body loss equals gamma (the pure-loss polynomial vanishes at
      y = 1 exactly), against 0.99 and 1.01; the end seat of three (m = 3) at
      gamma = sqrt 2, against 1.40 and 1.43, and the blocks holding its modes;
      the seat 0 of four at gamma^4 + gamma^2 = 1, after a pair has broken, by
      component.
  R5  The rate 0 and the kernel: the count of modes with Re(lambda) = 0 against
      4^b (m + 1), and the kernel against (m + 1) times the fillings of the
      blind modes whose frequency shift vanishes, uniform chain, gamma = 0.3.
  R6  Near misses at odd m: the smallest distance of a pinned-block mode from
      the line, a sum of one-body losses against gamma, in 50-digit arithmetic,
      at gamma from 1/5 to 1/100, and the rate below which it falls under the
      threshold at seat 0 of seven, with the double-precision count there.
  R7  Near misses at even m, outside the pinned blocks: at seat 1 of five, the
      nearest mode off the line in the whole Krylov chain and the threshold
      count, at gamma = 0.1, 0.05, 0.025, 0.0125 (a count that grows there is
      the threshold's, not the line's).
The default run writes one_lit_seat_krylov_chain.txt; --full adds N = 7 and
writes one_lit_seat_krylov_chain_full.txt, the run the page cites.
"""

import sys
import itertools
import random
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from one_lit_seat_centre_line import hopping, pure_loss_poly, self_partners  # noqa: E402

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"
RESULTS = RESULTS_DIR / "one_lit_seat_krylov_chain.txt"
RESULTS_FULL = RESULTS_DIR / "one_lit_seat_krylov_chain_full.txt"
_out = None
TOL = 1e-9


def log(msg=""):
    print(msg)
    _out.write(msg + "\n")


# ---------------------------------------------------------------- one body

def lanczos_exact(couplings, B):
    """Lanczos from e_B on the hopping matrix, exactly: returns (squared couplings,
    diagonal) as Fractions, without normalising (q_{k+1} = h q_k - a_k q_k - b_k q_{k-1})."""
    n = len(couplings) + 1
    h = sp.zeros(n, n)
    for b, J in enumerate(couplings):
        h[b, b + 1] = h[b + 1, b] = sp.Rational(J)
    q_prev, q = sp.zeros(n, 1), sp.zeros(n, 1)
    q[B] = 1
    beta2, alpha = [], []
    norm_prev = None
    for _ in range(n):
        nq = (q.T * q)[0]
        if nq == 0:
            break
        a = (q.T * h * q)[0] / nq
        alpha.append(a)
        nxt = h * q - a * q
        if norm_prev is not None:
            nxt -= (nq / norm_prev) * q_prev
        if all(x == 0 for x in nxt):
            break
        beta2.append((nxt.T * nxt)[0] / nq)
        q_prev, q, norm_prev = q, nxt, nq
    return beta2, alpha


def lie_dimension(couplings, B, field=None):
    """Real dimension of the Lie algebra generated by the light at every time, i*P_B(t) with
    P_B(t) = exp(-i h t) P_B exp(i h t), exactly over the rationals. The generators taken are the
    i^(1-k) ad_h^k(P_B), k = 0..2n, the derivatives of the time images at t = 0, so they lie in that
    algebra (they need not span the images themselves); each element is stored as its real and
    imaginary parts, and the set is closed under commutators. The algebra lies inside u(m) on the Krylov
    space, so a closure reaching m^2 shows it is all of u(m)."""
    n = len(couplings) + 1
    h = sp.zeros(n, n)
    for b, J in enumerate(couplings):
        h[b, b + 1] = h[b + 1, b] = sp.Rational(J)
    for l, f in (field or {}).items():
        h[l, l] += sp.Rational(f)
    P = sp.zeros(n, n)
    P[B, B] = 1
    rows, basis = [], []

    def add(M):
        r = [sp.re(x) for x in M] + [sp.im(x) for x in M]
        if sp.Matrix(rows + [r]).rank() > len(rows):
            rows.append(r)
            basis.append(M)
            return True
        return False

    A = P
    for k in range(2 * n + 1):
        add((sp.I ** ((1 - k) % 4) * A).expand())
        A = (h * A - A * h).expand()
    frontier = list(basis)
    while frontier:
        new = []
        for X in frontier:
            for C in list(basis):
                K = (X * C - C * X).expand()
                if any(x != 0 for x in K) and add(K):
                    new.append(K)
        frontier = new
    return len(basis), h


def krylov_rank(couplings, B):
    n = len(couplings) + 1
    h = sp.zeros(n, n)
    for b, J in enumerate(couplings):
        h[b, b + 1] = h[b + 1, b] = sp.Rational(J)
    e = sp.zeros(n, 1)
    e[B] = 1
    cols, v = [], e
    for _ in range(n):
        cols.append(v)
        v = h * v
    return sp.Matrix.hstack(*cols).rank()


# ---------------------------------------------------------------- blocks

def states(n, p):
    return [s for s in range(2 ** n) if bin(s).count("1") == p]


def jw(s, l):
    """sign of d_l^dag on |s>: (-1)^(occupied sites below l); site l is bit l."""
    return -1 if bin(s & ((1 << l) - 1)).count("1") % 2 else 1


def hamiltonian(n, bonds, delta=0, field=None, dtype=float):
    """(J/2)(XX + YY) per bond (i, j, J), plus J*delta*ZZ (the red control's ZZ term,
    integer in integer inputs), plus f Z_l; site l = bit l."""
    d = 2 ** n
    H = np.zeros((d, d), dtype=dtype)
    for (i, j, J) in bonds:
        for s in range(d):
            if ((s >> i) & 1) != ((s >> j) & 1):
                H[s ^ (1 << i) ^ (1 << j), s] += J
            if delta:
                zz = (1 - 2 * ((s >> i) & 1)) * (1 - 2 * ((s >> j) & 1))
                H[s, s] += J * delta * zz
    for l, f in (field or {}).items():
        for s in range(d):
            H[s, s] += f * (1 - 2 * ((s >> l) & 1))
    return H


def block_L(H, n, B, g, p, q):
    ks, bs = states(n, p), states(n, q)
    Hp, Hq = H[np.ix_(ks, ks)], H[np.ix_(bs, bs)]
    zB = lambda s: 1 - 2 * ((s >> B) & 1)
    Lh = np.kron(Hp, np.eye(len(bs))) - np.kron(np.eye(len(ks)), Hq.T)  # times -i
    D = np.diag([g * (zB(a) * zB(b) - 1) for a in ks for b in bs])
    return Lh, D  # L = -i*Lh + D


def ladder(n, p, q, kind):
    """Phi: (p,q) -> (p+1,q+1); S+: (p,q) -> (p+1,q-1). Integer matrices."""
    ks, bs = states(n, p), states(n, q)
    if kind == "phi":
        ko, bo = states(n, p + 1), states(n, q + 1)
    else:
        ko, bo = states(n, p + 1), states(n, q - 1)
    ki, bi = {s: k for k, s in enumerate(ko)}, {s: k for k, s in enumerate(bo)}
    M = np.zeros((len(ko) * len(bo), len(ks) * len(bs)), dtype=np.int64)
    for a, x in enumerate(ks):
        for b, y in enumerate(bs):
            for l in range(n):
                if (x >> l) & 1:
                    continue
                if kind == "phi" and not (y >> l) & 1:
                    M[ki[x | 1 << l] * len(bo) + bi[y | 1 << l], a * len(bs) + b] += jw(x, l) * jw(y, l)
                if kind == "splus" and (y >> l) & 1:
                    M[ki[x | 1 << l] * len(bo) + bi[y ^ 1 << l], a * len(bs) + b] += (-1) ** l * jw(x, l) * jw(y ^ 1 << l, l)
    return M


def _integer(x):
    """An integer small enough that every product the ladder check forms stays exact in double precision."""
    return float(x) == int(x) and abs(int(x)) <= 2 ** 20


def ladder_residuals(n, bonds, B, g, delta=0, field=None):
    """max |[L, Phi]| and |[L, S+]| over all blocks, real and imaginary parts apart. The inputs must be
    integers (couplings, rate, ZZ term, field): every entry is then a small integer, held exactly in double
    precision, and the residual is compared with 0.0 exactly."""
    if not (all(_integer(J) for (_, _, J) in bonds) and _integer(g) and _integer(delta)
            and all(_integer(f) for f in (field or {}).values())):
        raise ValueError("ladder_residuals takes integer inputs only")
    H = hamiltonian(n, bonds, delta, field)
    res = {"phi": 0.0, "splus": 0.0}
    for p in range(n + 1):
        for q in range(n + 1):
            for kind, (po, qo) in (("phi", (p + 1, q + 1)), ("splus", (p + 1, q - 1))):
                if not (0 <= po <= n and 0 <= qo <= n):
                    continue
                M = ladder(n, p, q, kind)
                Lh_i, D_i = block_L(H, n, B, g, p, q)
                Lh_o, D_o = block_L(H, n, B, g, po, qo)
                re = D_o @ M - M @ D_i          # real part of L_o M - M L_i
                im = Lh_o @ M - M @ Lh_i        # times -i
                res[kind] = max(res[kind], float(np.abs(re).max()), float(np.abs(im).max()))
    return res


def _ladder_or_zero(n, kind, p, q):
    """The map out of (p, q): phi to (p+1, q+1), splus to (p+1, q-1), sminus to (p-1, q+1); a zero
    matrix of the right shape where the target block does not exist (None if (p, q) does not)."""
    dim = lambda a, b: len(states(n, a)) * len(states(n, b)) if 0 <= a <= n and 0 <= b <= n else 0
    if not dim(p, q):
        return None
    to = {"phi": (p + 1, q + 1), "splus": (p + 1, q - 1), "sminus": (p - 1, q + 1)}[kind]
    if not dim(*to):
        return np.zeros((0, dim(p, q)), dtype=np.int64)
    if kind == "sminus":
        return ladder(n, p - 1, q + 1, "splus").T
    return ladder(n, p, q, kind)


def ladders_commute(n):
    """max |[Phi, S+]| and |[Phi, S-]| over every block, in integers."""
    worst = 0
    for p in range(n + 1):
        for q in range(n + 1):
            for second, (a, b) in (("splus", (1, -1)), ("sminus", (-1, 1))):
                X1 = _ladder_or_zero(n, second, p, q)          # second first
                Y1 = _ladder_or_zero(n, "phi", p + a, q + b) if X1 is not None and X1.shape[0] else None
                Y2 = _ladder_or_zero(n, "phi", p, q)
                X2 = _ladder_or_zero(n, second, p + 1, q + 1) if Y2.shape[0] else None
                left = Y1 @ X1 if Y1 is not None and Y1.shape[0] else None
                right = X2 @ Y2 if X2 is not None and X2.shape[0] else None
                if left is None and right is None:
                    continue
                if left is None:
                    worst = max(worst, int(np.abs(right).max()))
                elif right is None:
                    worst = max(worst, int(np.abs(left).max()))
                else:
                    worst = max(worst, int(np.abs(left - right).max()))
    return worst


def cartan_ok(n):
    """[X, X^dag] on every block (p,q), X = Phi or S+, against p+q-N and p-q times the identity."""
    inside = lambda a, b: 0 <= a <= n and 0 <= b <= n
    ok = True
    for p in range(n + 1):
        for q in range(n + 1):
            dim = len(states(n, p)) * len(states(n, q))
            for kind, step, val in (("phi", 1, p + q - n), ("splus", -1, p - q)):
                A = np.zeros((dim, dim), dtype=np.int64)
                if inside(p - 1, q - step):             # X X^dag: in from the block below
                    dn = ladder(n, p - 1, q - step, kind)
                    A += dn @ dn.T
                if inside(p + 1, q + step):             # X^dag X: out to the block above
                    up = ladder(n, p, q, kind)
                    A -= up.T @ up
                ok &= np.array_equal(A, val * np.eye(dim, dtype=np.int64))
    return ok


# ---------------------------------------------------------------- reads

WINDOW = {"on": 0.0, "off": np.inf}


def line_count(n, bonds, B, g, tol=TOL):
    """Modes with |Re(lambda) + gamma| < tol*max(1, gamma); the largest such deviation and the smallest
    deviation of any other mode are kept in WINDOW, so the run prints the gap the tolerance sits in."""
    H = hamiltonian(n, bonds)
    tot = 0
    for p in range(n + 1):
        for q in range(n + 1):
            Lh, D = block_L(H, n, B, g, p, q)
            dev = np.abs(np.linalg.eigvals(-1j * Lh + D).real + g) / max(1.0, g)
            on = dev < tol
            tot += int(np.sum(on))
            if on.any():
                WINDOW["on"] = max(WINDOW["on"], float(dev[on].max()))
            if (~on).any():
                WINDOW["off"] = min(WINDOW["off"], float(dev[~on].min()))
    return tot


def component_counts(n, bonds, B, g, tol=TOL):
    """{(j_eta, j_spin): (blocks met, line modes in each block met, dimensions per block)}."""
    H = hamiltonian(n, bonds)
    out = {}
    for p in range(n + 1):
        for q in range(n + 1):
            dim = len(states(n, p)) * len(states(n, q))
            Ce = np.zeros((dim, dim))
            Cs = np.zeros((dim, dim))
            if p + 1 <= n and q + 1 <= n:
                F = ladder(n, p, q, "phi").astype(float)
                Ce += F.T @ F
            if p + 1 <= n and q - 1 >= 0:
                S = ladder(n, p, q, "splus").astype(float)
                Cs += S.T @ S
            je, js = (p + q - n) / 2, (p - q) / 2
            Ce += (je * je + je) * np.eye(dim)
            Cs += (js * js + js) * np.eye(dim)
            w, V = np.linalg.eigh(Ce + np.pi * Cs)
            groups = {}
            for k in range(dim):
                v = V[:, k]
                ce, cs = v @ Ce @ v, v @ Cs @ v
                key = (round(np.sqrt(1 + 4 * ce) - 1) / 2, round(np.sqrt(1 + 4 * cs) - 1) / 2)
                groups.setdefault(key, []).append(k)
            Lh, D = block_L(H, n, B, g, p, q)
            L = -1j * Lh + D
            for key, idx in groups.items():
                Vk = V[:, idx]
                ev = np.linalg.eigvals(Vk.T @ L @ Vk)
                on = np.abs(ev.real + g) < tol * max(1.0, g)
                hits = int(np.sum(on))
                gap = min((min((abs(ev[k] - ev[j]) for j in range(len(ev)) if j != k), default=np.inf)
                           for k in np.flatnonzero(on)), default=np.inf)
                blocks, per, dims, gaps = out.get(key, (0, [], set(), np.inf))
                out[key] = (blocks + 1, per + [hits], dims | {len(idx)}, min(gaps, gap))
    return out


def rate_zero_counts(n, bonds, B, g, tol=TOL):
    """(modes with Re(lambda) = 0, modes with lambda = 0), the same hit test."""
    H = hamiltonian(n, bonds)
    rz = kz = 0
    for p in range(n + 1):
        for q in range(n + 1):
            Lh, D = block_L(H, n, B, g, p, q)
            ev = np.linalg.eigvals(-1j * Lh + D)
            rz += int(np.sum(np.abs(ev.real) < tol))
            kz += int(np.sum(np.abs(ev) < tol))
    return rz, kz


def zero_shift_fillings(couplings, B, tol=TOL):
    """Fillings (s, t) of the blind modes on ket and bra whose frequency shift E.s - E.t vanishes."""
    n = len(couplings) + 1
    h = np.zeros((n, n))
    for b, J in enumerate(couplings):
        h[b, b + 1] = h[b + 1, b] = float(J)
    w, V = np.linalg.eigh(h)
    E = [w[k] for k in range(n) if abs(V[B, k]) < 1e-9]
    sums = [sum(e for e, x in zip(E, bits) if x) for bits in itertools.product((0, 1), repeat=len(E))]
    return sum(1 for a in sums for c in sums if abs(a - c) < tol)


def pinned_near_miss(couplings, B, g, digits=50):
    """In the pinned blocks (p, 0) every eigenvalue is -i times a sum of p one-body eigenvalues of
    h - 2i*gamma*P_B, so its distance from the line is |sum of p losses - gamma|. The smallest such
    distance over every p and every set, the one-body spectrum taken in `digits`-digit arithmetic."""
    import mpmath as mp
    mp.mp.dps = digits
    n = len(couplings) + 1
    M = mp.matrix(n, n)
    for b, J in enumerate(couplings):
        M[b, b + 1] = M[b + 1, b] = mp.mpf(Fraction(J).numerator) / Fraction(J).denominator
    gm = mp.mpf(Fraction(g).numerator) / Fraction(g).denominator
    M[B, B] = -2j * gm
    losses = [-mp.im(e) for e in mp.eig(M, left=False, right=False)]
    return min(abs(sum(losses[i] for i in S) - gm)
               for p in range(1, n) for S in itertools.combinations(range(n), p))


def krylov_bonds(couplings, B):
    beta2, alpha = lanczos_exact(couplings, B)
    return [(k, k + 1, float(sp.sqrt(b2))) for k, b2 in enumerate(beta2)], len(beta2) + 1


def derived(m, b, selfs):
    """4^b * 2^(m/2) * (m/2+1)^2 where m is even and no Krylov mode is its own partner, else 0."""
    return 4 ** b * 2 ** (m // 2) * (m // 2 + 1) ** 2 if (m % 2 == 0 and selfs == 0) else 0


def selfs_exact(couplings, B, g):
    c = pure_loss_poly(hopping(len(couplings) + 1, couplings), B, Fraction(g).limit_denominator(1000))
    return self_partners([sp.re(x) for x in c])


def main():
    global _out
    full = "--full" in sys.argv
    target = RESULTS_FULL if full else RESULTS
    tmp = target.with_suffix(".tmp")
    _out = open(tmp, "w", encoding="utf-8", buffering=1)
    gammas = (0.1, 0.3, 0.7)
    rng = random.Random(20261212)
    failures = []
    read_mismatch = []

    log("One lit seat: the light sees the seat's Krylov chain")
    log("=" * 52)

    log("\nK1 Lanczos from e_B, exact: zero diagonal, and the length against F157")
    for n in range(3, 10):
        row = []
        for B in range(n):
            beta2, alpha = lanczos_exact([1] * (n - 1), B)
            m = len(beta2) + 1
            if any(a != 0 for a in alpha):
                failures.append(f"K1 diagonal N={n} B={B}")
            if m != n - (gcd(B + 1, n + 1) - 1):
                failures.append(f"K1 length N={n} B={B}: {m}")
            row.append(m)
            if n in (3, 5, 7) and B <= n // 2:
                log(f"    N={n} B={B}: squared couplings {[str(x) for x in beta2]}")
        log(f"  N={n}: m by seat {row}")
    for n in (4, 5, 6):
        for draw in range(2):
            J = [Fraction(rng.randint(5, 15), 10) for _ in range(n - 1)]
            log(f"    draw N={n}: J = {[str(x) for x in J]}")
            for B in range(n):
                beta2, alpha = lanczos_exact(J, B)
                if any(a != 0 for a in alpha) or len(beta2) + 1 != krylov_rank(J, B):
                    failures.append(f"K1 random N={n} J={J} B={B}")
    log("  random rational couplings N = 4, 5, 6 (two draws each): diagonal zero, length = Krylov rank: "
        + ("yes" if not any(f.startswith("K1 random") for f in failures) else "NO"))

    log("\nK3 the light seen as a Lie algebra, exact: the light at every time, i*P_B(t), generates all of u(m)")
    log("  on the Krylov space (and nothing on the blind modes, which it never touches), dimension m^2:")
    for n in range(3, 7):
        row = []
        for B in range(n):
            d, h = lie_dimension([1] * (n - 1), B)
            m = krylov_rank([1] * (n - 1), B)
            expect = m * m
            if d != expect:
                failures.append(f"K3 N={n} B={B}: {d} against {expect}")
            row.append(f"{d}/{expect}")
        log(f"  N={n}: dim against m^2 by seat {row}")
    for (J, B, field) in (([Fraction(7, 10), Fraction(13, 10), Fraction(1, 2)], 1, None),
                          ([1, 1, 1, 1], 2, {0: Fraction(1, 3), 4: Fraction(1, 3)}),
                          ([Fraction(11, 10), Fraction(3, 2), Fraction(7, 10), Fraction(7, 10)], 3, {2: Fraction(1, 5)})):
        d, h = lie_dimension(J, B, field)
        n = len(J) + 1
        e = sp.zeros(n, 1)
        e[B] = 1
        m = sp.Matrix.hstack(*[(h ** k) * e for k in range(n)]).rank()
        expect = m * m
        if d != expect:
            failures.append(f"K3 J={J} B={B} field={field}: {d} against {expect}")
        log(f"  couplings {[str(x) for x in J]}, seat {B}, Z field {field}: {d} against {expect}")

    log("\nK2 the two ladders against L at one lit seat, integer arithmetic (max |entry| of the commutator):")
    for n in (3, 4, 5):
        for label, bonds in (("uniform", [(b, b + 1, 1) for b in range(n - 1)]),
                             ("random", [(b, b + 1, rng.randint(1, 5)) for b in range(n - 1)])):
            worst = {"phi": 0, "splus": 0}
            for B in range(n):
                r = ladder_residuals(n, bonds, B, g=3)
                worst = {k: max(worst[k], r[k]) for k in worst}
            if worst["phi"] or worst["splus"]:
                failures.append(f"K2 N={n} {label}: {worst}")
            log(f"  N={n} {label} couplings {[J for (_, _, J) in bonds]}, rate 3, every seat: {worst}")
        # the commutator is linear in every coupling and in the rate: zero for each unit bond alone and for
        # the light alone is zero at every real coupling profile and rate
        parts = [ladder_residuals(n, [(b, b + 1, 1)], B, g=0) for b in range(n - 1) for B in (0,)]
        parts += [ladder_residuals(n, [], B, g=1) for B in range(n)]
        lin = max(max(r.values()) for r in parts)
        if lin != 0.0:
            failures.append(f"K2 linear parts N={n}: {lin}")
        log(f"  N={n} each unit bond alone and the light alone at each seat: max residual {lin}")
        if not cartan_ok(n):
            failures.append(f"K2 Cartan N={n}")
        mutual = ladders_commute(n)
        if mutual != 0:
            failures.append(f"K2 [Phi, S+-] N={n}: {mutual}")
        log(f"  N={n} the two ladders with each other, [Phi, S+] and [Phi, S-]: max |entry| {mutual}")
    log("  Cartan relations [Phi, Phi^dag] = p+q-N, [S+, S-] = p-q exact at N = 3, 4, 5 (the normalisation; the")
    log("  signs and the stagger are carried by the commutators with L above): "
        + ("yes" if not any("Cartan" in f for f in failures) else "NO"))
    red_zz = ladder_residuals(4, [(b, b + 1, 1) for b in range(3)], 1, 3, delta=1)
    red_f = ladder_residuals(4, [(b, b + 1, 1) for b in range(3)], 1, 3, field={2: 1})
    log(f"  RED N=4 seat 1, ZZ term: {red_zz}; Z field on site 2: {red_f}")
    if not (red_zz["phi"] and red_zz["splus"] and red_f["splus"] and not red_f["phi"]):
        failures.append(f"RED control: zz {red_zz}, field {red_f}")

    log("\nR1 centre-line count of the chain against 4^b times the Krylov chain's, and the")
    log("derived part 4^b * 2^(m/2) * (m/2+1)^2 (even m, no pair broken), at gamma 0.1, 0.3, 0.7:")
    sizes = range(3, 8) if full else range(3, 7)
    krylov_chains = {}
    for n in sizes:
        for B in range(n):
            if n == 7 and B > 3:
                continue
            kb, m = krylov_bonds([1] * (n - 1), B)
            b = n - m
            chain = [line_count(n, [(k, k + 1, 1.0) for k in range(n - 1)], B, g) for g in gammas]
            kryl = [line_count(m, kb, 0, g) if m > 1 else 0 for g in gammas]
            krylov_chains[(n, B)] = (m, kb)
            match = chain == [4 ** b * x for x in kryl]
            if not match:
                read_mismatch.append(f"R1 N={n} B={B}")
            der = [derived(m, b, selfs_exact([1] * (n - 1), B, g)) for g in gammas]
            log(f"  N={n} B={B}: m={m} b={b}  chain {chain}  4^b x Krylov {[4 ** b * x for x in kryl]}"
                f"  {'equal' if match else 'DIFFER'}  derived {der}")
    log("  random rational couplings in [1/2, 3/2], two draws per N:")
    for n in (4, 5, 6):
        for draw in range(2):
            J = [Fraction(rng.randint(5, 15), 10) for _ in range(n - 1)]
            for B in range(n):
                kb, m = krylov_bonds(J, B)
                b = n - m
                chain = [line_count(n, [(k, k + 1, float(J[k])) for k in range(n - 1)], B, g) for g in gammas]
                kryl = [line_count(m, kb, 0, g) if m > 1 else 0 for g in gammas]
                match = chain == [4 ** b * x for x in kryl]
                if not match:
                    read_mismatch.append(f"R1 N={n} J={J} B={B}")
                der = [derived(m, b, selfs_exact(J, B, g)) for g in gammas]
                log(f"  N={n} J={[str(x) for x in J]} B={B}: m={m} b={b}  chain {chain}"
                    f"  {'equal' if match else 'DIFFER'}  derived {der}")
    log(f"  the window over these counts (the uniform chains and the random draws): the largest"
        f" |Re(lambda) + gamma|/max(1, gamma) counted on the line is {WINDOW['on']:.1e}, the smallest of any other"
        f" mode {WINDOW['off']:.1e}")
    WINDOW["on"], WINDOW["off"] = 0.0, np.inf
    log("  the chain 3, 4, 5, 4 at seat 1, whose Krylov chain 5, 4, 5 the typed witness counts exactly,")
    log("  at gamma 1, 2, 3:")
    kb, m = krylov_bonds([3, 4, 5, 4], 1)
    chain = [line_count(5, [(k, k + 1, J) for k, J in enumerate([3.0, 4.0, 5.0, 4.0])], 1, g) for g in (1.0, 2.0, 3.0)]
    kryl = [line_count(m, kb, 0, g) for g in (1.0, 2.0, 3.0)]
    log(f"  N=5 J=[3, 4, 5, 4] B=1: Krylov couplings {[x[2] for x in kb]}  chain {chain}  Krylov {kryl}"
        f"  {'equal' if chain == [4 * x for x in kryl] else 'DIFFER'}")
    if chain != [4 * x for x in kryl]:
        read_mismatch.append("R1 chain 3, 4, 5, 4")
    asym, near = {}, {}
    for B in (0, 3):
        for g in (1.0, 2.0):
            keep = dict(WINDOW)
            WINDOW["on"], WINDOW["off"] = 0.0, np.inf
            asym[(B, g)] = line_count(4, [(0, 1, 1.0), (1, 2, 2.0), (2, 3, 3.0)], B, g)
            near[(B, g)] = WINDOW["off"] * max(1.0, g)
            WINDOW["on"], WINDOW["off"] = max(keep["on"], WINDOW["on"]), min(keep["off"], WINDOW["off"])
    log(f"  the chain 1, 2, 3 at its two ends, gamma 1, 2: seat 0 {[asym[(0, g)] for g in (1.0, 2.0)]}, seat 3"
        f" {[asym[(3, g)] for g in (1.0, 2.0)]}; the nearest mode off the line, absolute:"
        f" {[f'{near[(B, g)]:.2e}' for B in (0, 3) for g in (1.0, 2.0)]}")
    c = pure_loss_poly(hopping(4, [1, 2, 3]), 3, Fraction(2))
    yy = sp.Symbol("y")
    log(f"  its pure-loss polynomial at seat 3, gamma 2: {sp.factor(sum(x * yy ** (len(c) - 1 - k) for k, x in enumerate(c)))}")
    log(f"  the window over these two integer chains: {WINDOW['on']:.1e} on the line, {WINDOW['off']:.1e} the nearest other")
    log("  (where this window closes the double-precision count is not to be trusted; the typed exact counter,")
    log("  OneLitSeatKrylovChainClaimTests, pins the counts of the chain 1, 2, 3)")

    log("\nR2 the Krylov chains' line modes by component (j_eta, j_spin):")
    log("   component: blocks met, line modes per block, dimension per block")
    seen = set()
    for (n, B), (m, kb) in sorted(krylov_chains.items()):
        key = tuple(round(x[2], 12) for x in kb)
        if m % 2 or key in seen:
            continue
        seen.add(key)
        for g in gammas:
            comps = component_counts(m, kb, 0, g)
            tot = sum(sum(hits) for (_, hits, _, _) in comps.values())
            log(f"  m={m} (from N={n} B={B}), couplings {[round(x[2], 4) for x in kb]}, gamma {g}: total {tot}")
            gaps = [gp for (_, hits, _, gp) in comps.values() if max(hits)]
            log(f"     smallest distance from a mode on the line to another eigenvalue of its component piece: "
                f"{min(gaps):.2e}")
            for c, (blocks, hits, dims, _) in sorted(comps.items()):
                if max(hits):
                    tag = "equal spins" if c[0] == c[1] else "UNEQUAL"
                    log(f"     {c}: {blocks}, {sorted(set(hits))}, {sorted(dims)}  {tag}")

    log("\nR3 odd m: the Krylov chain's line count at gamma 0.1, 0.3, 0.7:")
    for (n, B), (m, kb) in sorted(krylov_chains.items()):
        if m % 2:
            log(f"  N={n} B={B}: m={m}  {[line_count(m, kb, 0, g) for g in gammas]}")

    log("\nR4 crossings at isolated rates (a mode of a component with unequal spins passing the line):")
    c = pure_loss_poly(hopping(5, [1] * 4), 2, Fraction(1))
    y = sp.Symbol("y")
    q = sp.Poly(sum(x * y ** (len(c) - 1 - k) for k, x in enumerate(c)), y)
    log(f"  N=5 B=2 (m=3): the pure-loss polynomial at gamma = 1 is {sp.factor(q.as_expr())}; its value at y = 1: {q.eval(1)}")
    log(f"  line count at gamma 0.99, 1, 1.01: {[line_count(5, [(k, k + 1, 1.0) for k in range(4)], 2, g) for g in (0.99, 1.0, 1.01)]}")
    r2 = float(np.sqrt(2))
    u3 = [(0, 1, 1.0), (1, 2, 1.0)]
    H3 = hamiltonian(3, u3)
    blocks = [(p, q) for p in range(4) for q in range(4)
              if np.sum(np.abs(np.linalg.eigvals(-1j * block_L(H3, 3, 0, r2, p, q)[0] + block_L(H3, 3, 0, r2, p, q)[1]).real + r2)
                        < TOL * r2)]
    log(f"  N=3 B=0 (m=3, the end seat): line count at gamma 1.40, sqrt 2, 1.43:"
        f" {[line_count(3, u3, 0, g) for g in (1.40, r2, 1.43)]}; the blocks holding them at sqrt 2: {blocks}")
    gx = float(np.sqrt((np.sqrt(5) - 1) / 2))
    comps = component_counts(4, [(k, k + 1, 1.0) for k in range(3)], 0, gx)
    split = {c: (blocks, sorted(set(hits))) for c, (blocks, hits, _, _) in sorted(comps.items()) if max(hits)}
    log(f"  N=4 B=0 at gamma^4 + gamma^2 = 1 (gamma = {gx:.6f}): self-partners {selfs_exact([1] * 3, 0, Fraction(gx).limit_denominator(10 ** 6))},"
        f" line count {line_count(4, [(k, k + 1, 1.0) for k in range(3)], 0, gx)}, by component {split}")

    log("\nR6 near misses at odd m: in the pinned blocks the distance of a mode from the line is |a sum of")
    log("  one-body losses - gamma|; its smallest value, one-body spectrum in 50-digit arithmetic, uniform chain:")
    for (n, B) in ((3, 0), (5, 0), (7, 0), (7, 2)):
        row = [f"{float(pinned_near_miss([1] * (n - 1), B, g)):.3e}" for g in
               (Fraction(1, 5), Fraction(1, 10), Fraction(1, 20), Fraction(1, 40), Fraction(1, 100))]
        log(f"  N={n} B={B}: at gamma 1/5, 1/10, 1/20, 1/40, 1/100: {row}")
    lo, hi = Fraction(1, 40), Fraction(1, 10)          # the miss is below 1e-9 at lo, above at hi
    for _ in range(30):
        mid = (lo + hi) / 2
        if pinned_near_miss([1] * 6, 0, mid) < 1e-9:
            lo = mid
        else:
            hi = mid
    log(f"  N=7 B=0: the pinned miss equals the threshold 1e-9 at gamma = {float(lo):.4f}; the double-precision")
    log(f"  count there at gamma 0.045 and 0.0475: {[line_count(7, [(k, k + 1, 1.0) for k in range(6)], 0, g) for g in (0.045, 0.0475)]}")

    log("\nR7 near misses at even m, outside the pinned blocks: seat 1 of five (m = 4, blind 1), the whole")
    log("  Krylov chain; the nearest mode off the line, |Re(lambda) + gamma|, and the chain's threshold count:")
    kb, m = krylov_bonds([1] * 4, 1)
    for g in (0.1, 0.05, 0.025, 0.0125):
        WINDOW["on"], WINDOW["off"] = 0.0, np.inf
        cnt = line_count(m, kb, 0, g)
        log(f"  gamma {g}: the nearest mode the threshold leaves off the line {WINDOW['off'] * max(1.0, g):.3e},"
            f" chain count 4 x {cnt} = {4 * cnt}")

    log("\nR5 the rate 0 (F66's pole; by F1 the same at 2 gamma) and the kernel, uniform chain, gamma 0.3:")
    log("  modes with Re(lambda) = 0 against 4^b (m + 1); the kernel against (m + 1) times the fillings")
    log("  of the blind modes whose frequency shift vanishes:")
    for (n, B), (m, kb) in sorted(krylov_chains.items()):
        b = n - m
        rz, kz = rate_zero_counts(n, [(k, k + 1, 1.0) for k in range(n - 1)], B, 0.3)
        zs = zero_shift_fillings([1] * (n - 1), B)
        log(f"  N={n} B={B}: m={m} b={b}  Re = 0: {rz} against {4 ** b * (m + 1)}   kernel: {kz} against {(m + 1) * zs}"
            f" ({zs} fillings)")

    log("\nREAD MISMATCHES: " + (", ".join(read_mismatch) if read_mismatch else "none"))
    log("\n" + ("ALL GATES PASS" if not failures else "FAILURES:\n  " + "\n  ".join(failures)))
    _out.close()
    tmp.replace(target)  # the cited file is replaced only by a finished run
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
