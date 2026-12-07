"""The centre line on the XY chain, read component by component under its two ladders.

Gate for the section "On the XY chain: two ladders, and the fold between them" of
experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md. About a minute and a half; writes
simulations/results/centre_line_multiplets.txt and exits 0 only if every check passes.

Setting, as in simulations/centre_line_across_the_light.py, whose builders are copied here rather than imported
(sections (E) to (H) read that script's committed run, and (F) the census and exact-count tables of
experiments/spectral/F89_PATH_K_DIABOLIC.md): the open chain, H = sum_b J_b (XX + YY + Delta ZZ), so a hop has the
matrix element 2 J_b; Z light at integer rates g_l over a common denominator s, gamma_l = g_l / s.
On a block (p, q) (ket popcount, bra popcount) the script works with Y := i s (L + sigma) = s A + i E,
A = ad_H, E = s (D + sigma) = diag(sum_l g_l eps_l), eps_l = +1 where ket and bra agree at site l
and -1 where they disagree. A mode on the centre line Re lambda = -sigma is a real eigenvalue of Y.

The two ladders (F142; docs/proofs/PROOF_FROZEN_BAND_SO4.md Section 2), sites counted from 0,
s_l(x) = (-1)^(number of 1s of x below l):
  Phi(|a><b|) = sum over l with a_l = b_l = 0 of s_l(a) s_l(b) |a + e_l><b + e_l|            (p, q) -> (p+1, q+1)
  S+(|a><b|)  = sum over l with a_l = 0, b_l = 1 of (-1)^l s_l(a) s_l(b) |a + e_l><b - e_l|   (p, q) -> (p+1, q-1)
Their Casimirs, times four so that they are integer matrices, on a block (p, q):
  4 C_spin = 4 S- S+ + (p - q)(p - q + 2), S- = S+ transposed; eigenvalue 4 j_spin (j_spin + 1)
  4 C_eta  = 4 Phi^T Phi + m (m + 2), m = p + q - N;         eigenvalue 4 j_eta (j_eta + 1)
A component of a block (an isotypic component of the two SU(2)s, read in that block) is the joint
eigenspace (j_eta, j_spin) of the two Casimirs, printed in F142's order.
The fold: R(|a><b|) = |a><complement of b|, (p, q) -> (p, N - q), followed by complex conjugation of
the coefficients; R A R^T = A and R E R^T = -E make it carry L + sigma to -(L + sigma).

Exact routes: identities as integer matrices compared with == 0; ranks and nullspaces over Z
(python-flint); a component's matrix restricted exactly from a rational basis; line counts as real roots of
its characteristic polynomial, through the real embedding [[Xr, -Xi], [Xi, Xr]], whose characteristic
polynomial is p * conj(p), each real root of p doubled, the real roots of its squarefree factors
isolated by Arb (python-flint writes a real root with imaginary part exactly zero); characteristic
polynomials over Z[i] by sympy's DomainMatrix, as in simulations/centre_line_across_the_light.py. Two
readings are floats: the zeros of the weak-light compression, with the criterion of section (D) of
simulations/centre_line_across_the_light.py (|e| < 1e-9, Bohr clusters split at gaps > 1e-8), the largest
value counted and the smallest not counted gated apart; and the isolation in frequency of the 24 line modes
within the component (1, 1), read by an eigensolver at the rounding floor 100 eps ||L||.
The lattice-wide counts read six blocks that between them hold every component, (0,3), (1,2), (2,3), (1,3),
(2,2) and (3,3), and carry each component's count to its other blocks by the ladders (a component has one
spectrum in all its blocks); sections (G), (H) and (I) read every block.
"""
import itertools
import os
import re
import sys
import time
from fractions import Fraction
from math import comb, lcm

import numpy as np
import flint
from sympy.polys.domains import ZZ_I
from sympy.polys.matrices import DomainMatrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'centre_line_multiplets.txt')
MAIN_RUN = os.path.join(HERE, 'results', 'centre_line_across_the_light.txt')
LINES, FAILS = [], []
T0 = time.time()


def say(s=''):
    print(s, flush=True)
    LINES.append(s)


def check(name, ok, detail=''):
    tag = 'PASS' if ok else 'FAIL'
    say(f'  [{tag}] {name}' + (f'  ({detail})' if detail != '' else ''))
    if not ok:
        FAILS.append(name)
    return ok


# ------------------------------------------------------------------ the generator, block by block

def configs(n, p):
    return [sum(1 << i for i in c) for c in itertools.combinations(range(n), p)]


def h_act(x, delta, bonds):
    out, diag = {}, 0
    for (a, b, J) in bonds:
        za, zb = 1 - 2 * ((x >> a) & 1), 1 - 2 * ((x >> b) & 1)
        diag += delta * J * za * zb
        if za != zb:
            x2 = x ^ ((1 << a) | (1 << b))
            out[x2] = out.get(x2, 0) + 2 * J
    if diag:
        out[x] = out.get(x, 0) + diag
    return out


def jw(x, l):
    return -1 if bin(x & ((1 << l) - 1)).count('1') % 2 else 1


class Chain:
    def __init__(self, n, delta=0, J=None, g=None, s=1):
        self.n, self.delta, self.s = n, delta, s
        J = J or [1] * (n - 1)
        self.bonds = [(l, l + 1, J[l]) for l in range(n - 1)]
        self.g = g or [1] * n
        self.idx = {}
        cfg = {p: configs(n, p) for p in range(n + 1)}
        for p in range(n + 1):
            for q in range(n + 1):
                self.idx[(p, q)] = {c: i for i, c in enumerate((a, b) for a in cfg[p] for b in cfg[q])}
        self._A, self._E = {}, {}

    def ok(self, p, q):
        return 0 <= p <= self.n and 0 <= q <= self.n

    def dim(self, p, q):
        return len(self.idx[(p, q)])

    def A(self, p, q):
        if (p, q) not in self._A:
            ix = self.idx[(p, q)]
            M = np.zeros((len(ix), len(ix)), dtype=np.int64)
            for (a, b), col in ix.items():
                for a2, h in h_act(a, self.delta, self.bonds).items():
                    M[ix[(a2, b)], col] += h
                for b2, h in h_act(b, self.delta, self.bonds).items():
                    M[ix[(a, b2)], col] -= h
            self._A[(p, q)] = M
        return self._A[(p, q)]

    def E(self, p, q):
        if (p, q) not in self._E:
            ix = self.idx[(p, q)]
            e = np.zeros(len(ix), dtype=np.int64)
            for (a, b), col in ix.items():
                e[col] = sum(self.g[l] * (1 if ((a >> l) & 1) == ((b >> l) & 1) else -1) for l in range(self.n))
            self._E[(p, q)] = np.diag(e)
        return self._E[(p, q)]

    def ham(self, p, q):
        """Hamming distance k of every cell of the block."""
        return np.array([bin(a ^ b).count('1') for (a, b) in self.idx[(p, q)]])

    def Phi(self, p, q):
        src, tgt = self.idx[(p, q)], self.idx[(p + 1, q + 1)]
        M = np.zeros((len(tgt), len(src)), dtype=np.int64)
        for (a, b), col in src.items():
            for l in range(self.n):
                if not (a >> l) & 1 and not (b >> l) & 1:
                    M[tgt[(a | 1 << l, b | 1 << l)], col] += jw(a, l) * jw(b, l)
        return M

    def Sp(self, p, q, stagger=True):
        src, tgt = self.idx[(p, q)], self.idx[(p + 1, q - 1)]
        M = np.zeros((len(tgt), len(src)), dtype=np.int64)
        for (a, b), col in src.items():
            for l in range(self.n):
                if not (a >> l) & 1 and (b >> l) & 1:
                    sign = ((-1) ** l if stagger else 1) * jw(a, l) * jw(b, l)
                    M[tgt[(a | 1 << l, b ^ 1 << l)], col] += sign
        return M

    def R(self, p, q):
        full = (1 << self.n) - 1
        src, tgt = self.idx[(p, q)], self.idx[(p, self.n - q)]
        M = np.zeros((len(tgt), len(src)), dtype=np.int64)
        for (a, b), col in src.items():
            M[tgt[(a, b ^ full)], col] = 1
        return M

    def T(self, p, q):
        """the transpose, (p, q) -> (q, p)."""
        src, tgt = self.idx[(p, q)], self.idx[(q, p)]
        M = np.zeros((len(tgt), len(src)), dtype=np.int64)
        for (a, b), col in src.items():
            M[tgt[(b, a)], col] = 1
        return M

    def C_spin4(self, p, q):
        M = (p - q) * (p - q + 2) * np.eye(self.dim(p, q), dtype=np.int64)
        if self.ok(p + 1, q - 1):
            S = self.Sp(p, q)
            M = M + 4 * S.T @ S
        return M

    def C_eta4(self, p, q):
        m = p + q - self.n
        M = m * (m + 2) * np.eye(self.dim(p, q), dtype=np.int64)
        if self.ok(p + 1, q + 1):
            W = self.Phi(p, q)
            M = M + 4 * W.T @ W
        return M


def maxabs(M):
    return int(np.abs(M).max(initial=0))


# ------------------------------------------------------------------ components

def mult(nn, s2):
    """multiplicity of spin s2/2 in nn spins one half."""
    if (nn - s2) % 2 or s2 > nn or s2 < 0:
        return 0
    k = (nn - s2) // 2
    return comb(nn, k) - (comb(nn, k - 1) if k >= 1 else 0)


def predicted_dim(n, e2, s2):
    """dimension of the component (j_eta, j_spin) = (e2/2, s2/2) in one block: a lit site carries half a unit of
    j_spin, an unlit one half a unit of j_eta."""
    return sum(comb(n, k) * mult(k, s2) * mult(n - k, e2) for k in range(n + 1))


def label(e2, s2):
    f = lambda v: str(v // 2) if v % 2 == 0 else f'{v}/2'
    return f'({f(e2)}, {f(s2)})'


def parts(ch, p, q):
    """{(2 j_eta, 2 j_spin): integer basis (list of columns as rows)} of block (p, q)."""
    n, d = ch.n, ch.dim(p, q)
    Cs, Ce = ch.C_spin4(p, q), ch.C_eta4(p, q)
    out = {}
    for s2 in range(abs(p - q), n + 1, 2):
        for e2 in range(abs(p + q - n), n + 1, 2):
            stack = np.vstack([Cs - s2 * (s2 + 2) * np.eye(d, dtype=np.int64),
                               Ce - e2 * (e2 + 2) * np.eye(d, dtype=np.int64)])
            X, nul = flint.fmpz_mat(stack.tolist()).nullspace()
            if nul:
                out[(e2, s2)] = [[int(X[i, j]) for j in range(nul)] for i in range(d)]
    return out


def restrict(B, M):
    """X with M B = B X, exactly, from d independent rows of B."""
    d = len(B[0])
    Bq = flint.fmpq_mat(B)
    rr, rank = flint.fmpq_mat([list(r) for r in zip(*B)]).rref()
    piv, r = [], 0
    for c in range(len(B)):
        if r < rank and rr[r, c] != 0:
            piv.append(c)
            r += 1
    assert len(piv) == d
    MB = flint.fmpq_mat(M.tolist()) * Bq
    X = flint.fmpq_mat([[Bq[i, j] for j in range(d)] for i in piv]).solve(
        flint.fmpq_mat([[MB[i, j] for j in range(d)] for i in piv]))
    assert all(v == 0 for v in (MB - Bq * X).entries())
    return X


def real_roots(fq):
    """(real roots with multiplicity, multiplicity of the root 0) of a rational polynomial, exactly."""
    f = fq.numer()
    if f.degree() <= 0:
        return 0, 0
    tot = zero = 0
    for g, m in f.factor_squarefree()[1]:
        tot += m * sum(mu for root, mu in g.complex_roots() if root.imag == 0)
        if g.coeffs()[0] == 0:
            zero += m
    return tot, zero


def line_count(Xr, Xi):
    """(on the line, at the point) for Y = Xr + i Xi."""
    d = Xr.nrows()
    top = [[Xr[i, j] for j in range(d)] + [-Xi[i, j] for j in range(d)] for i in range(d)]
    bot = [[Xi[i, j] for j in range(d)] + [Xr[i, j] for j in range(d)] for i in range(d)]
    tot, zero = real_roots(flint.fmpq_mat(top + bot).charpoly())
    assert tot % 2 == 0 and zero % 2 == 0
    return tot // 2, zero // 2


def part_counts(ch, p, q):
    """{component: (dim, on the line, at the point)} of block (p, q)."""
    out = {}
    for key, B in parts(ch, p, q).items():
        out[key] = (len(B[0]),) + line_count(restrict(B, ch.s * ch.A(p, q)), restrict(B, ch.E(p, q)))
    return out


def whole_count(ch, p, q):
    return line_count(flint.fmpq_mat((ch.s * ch.A(p, q)).tolist()), flint.fmpq_mat(ch.E(p, q).tolist()))


def charpoly_zi(mats):
    """characteristic polynomials over Z[i] of delta (Xr + i Xi), one common delta for all."""
    den = 1
    for Xr, Xi in mats:
        for M in (Xr, Xi):
            for v in M.entries():
                den = lcm(den, int(v.q))
    out = []
    for Xr, Xi in mats:
        d = Xr.nrows()
        rows = [[ZZ_I(int(Xr[i, j] * den), int(Xi[i, j] * den)) for j in range(d)] for i in range(d)]
        out.append(DomainMatrix(rows, (d, d), ZZ_I).charpoly())
    return out


def main_run_value(pattern):
    """a number printed by the committed run of centre_line_across_the_light.py (the second route)."""
    try:
        text = open(MAIN_RUN, encoding='utf-8').read()
    except OSError:
        return None
    m = re.search(pattern, text)
    return m.groups() if m else None


# ------------------------------------------------------------------ (A) the ladders and the fold

def section_A():
    say('(A) the two ladders and the fold, as integer matrices compared with == 0')
    rng = np.random.default_rng(20261204)
    J6 = [int(v) for v in rng.integers(1, 6, size=5)]
    g6 = [int(v) for v in rng.integers(1, 9, size=6)]
    for ch, lab in [(Chain(4), 'XY N=4'), (Chain(5), 'XY N=5'), (Chain(6), 'XY N=6'),
                    (Chain(6, J=J6, g=g6), f'XY N=6, couplings {J6}, rates {g6}')]:
        n = ch.n
        wl = ws = wlo = wsl = wl2 = wc = wcm = wrr = wf1 = wf2 = wf3 = 0
        for p in range(n + 1):
            for q in range(n + 1):
                A, E, d = ch.A(p, q), ch.E(p, q), ch.dim(p, q)
                if ch.ok(p + 1, q + 1):
                    W = ch.Phi(p, q)
                    wl = max(wl, maxabs(ch.A(p + 1, q + 1) @ W - W @ A), maxabs(ch.E(p + 1, q + 1) @ W - W @ E))
                    # the lowering map Phi^T, (p+1,q+1) -> (p,q)
                    wlo = max(wlo, maxabs(A @ W.T - W.T @ ch.A(p + 1, q + 1)), maxabs(E @ W.T - W.T @ ch.E(p + 1, q + 1)))
                if ch.ok(p + 1, q - 1):
                    S = ch.Sp(p, q)
                    ws = max(ws, maxabs(ch.A(p + 1, q - 1) @ S - S @ A), maxabs(ch.E(p + 1, q - 1) @ S - S @ E))
                    # the lowering map S- = S+^T, (p+1,q-1) -> (p,q)
                    wlo = max(wlo, maxabs(A @ S.T - S.T @ ch.A(p + 1, q - 1)), maxabs(E @ S.T - S.T @ ch.E(p + 1, q - 1)))
                if ch.ok(p - 1, q + 1) and ch.ok(p, q + 2) and ch.ok(p + 1, q + 1):
                    # Phi S- = S- Phi from (p,q) to (p,q+2)
                    wcm = max(wcm, maxabs(ch.Phi(p - 1, q + 1) @ ch.Sp(p - 1, q + 1).T - ch.Sp(p, q + 2).T @ ch.Phi(p, q)))
                c1 = np.zeros((d, d), dtype=np.int64)
                if ch.ok(p - 1, q + 1):
                    Si = ch.Sp(p - 1, q + 1)
                    c1 = c1 + Si @ Si.T
                if ch.ok(p + 1, q - 1):
                    So = ch.Sp(p, q)
                    c1 = c1 - So.T @ So
                wsl = max(wsl, maxabs(c1 - (p - q) * np.eye(d, dtype=np.int64)))
                c2 = np.zeros((d, d), dtype=np.int64)
                if ch.ok(p - 1, q - 1):
                    Wi = ch.Phi(p - 1, q - 1)
                    c2 = c2 + Wi @ Wi.T
                if ch.ok(p + 1, q + 1):
                    Wo = ch.Phi(p, q)
                    c2 = c2 - Wo.T @ Wo
                wl2 = max(wl2, maxabs(c2 - (p + q - n) * np.eye(d, dtype=np.int64)))
                if ch.ok(p + 1, q - 1) and ch.ok(p + 1, q + 1) and ch.ok(p + 2, q):
                    wc = max(wc, maxabs(ch.Phi(p + 1, q - 1) @ ch.Sp(p, q) - ch.Sp(p + 1, q + 1) @ ch.Phi(p, q)))
                R = ch.R(p, q)
                if ch.ok(p + 1, q - 1):
                    # F142's R Phi R = S+ (sites counted from 0): (p,q) -> (p,N-q) -> (p+1,N-q+1) -> (p+1,q-1)
                    wrr = max(wrr, maxabs(ch.R(p + 1, n - q + 1) @ ch.Phi(p, n - q) @ R - ch.Sp(p, q)))
                wf1 = max(wf1, maxabs(R @ ch.C_spin4(p, q) @ R.T - ch.C_eta4(p, n - q)))
                wf2 = max(wf2, maxabs(R @ ch.C_eta4(p, q) @ R.T - ch.C_spin4(p, n - q)))
                wf3 = max(wf3, maxabs(R @ A @ R.T - ch.A(p, n - q)), maxabs(R @ E @ R.T + ch.E(p, n - q)))
        check(f'{lab}: Phi and S+ commute with the Hamiltonian term and the light on every block, and so do Phi^T and S-',
              wl == 0 and ws == 0 and wlo == 0, f'{wl}, {ws}, {wlo}')
        check(f'{lab}: [S+, S-] = p - q and [Phi, Phi^T] = p + q - N on every block; Phi S+ = S+ Phi and Phi S- = S- Phi',
              wsl == 0 and wl2 == 0 and wc == 0 and wcm == 0, f'{wsl}, {wl2}, {wc}, {wcm}')
        check(f'{lab}: R Phi R = S+; the fold carries 4 C_spin on (p,q) to 4 C_eta on (p,N-q) and back, and L + sigma to -(L + sigma)',
              wrr == 0 and wf1 == 0 and wf2 == 0 and wf3 == 0, f'{wrr}, {wf1}, {wf2}, {wf3}')
    # controls, each meant to go red
    ch = Chain(4, delta=1)
    r = max(maxabs(ch.A(p + 1, q + 1) @ ch.Phi(p, q) - ch.Phi(p, q) @ ch.A(p, q))
            for p in range(4) for q in range(4))
    r2 = max(maxabs(ch.A(p + 1, q - 1) @ ch.Sp(p, q) - ch.Sp(p, q) @ ch.A(p, q))
             for p in range(4) for q in range(1, 5))
    check('control, the Heisenberg chain (ZZ on) at N = 4: both ladders fail the Hamiltonian term', r > 0 and r2 > 0, f'{r}, {r2}')
    ch = Chain(5)
    rh = max(maxabs(ch.A(p + 1, q - 1) @ ch.Sp(p, q, stagger=False) - ch.Sp(p, q, stagger=False) @ ch.A(p, q))
             for p in range(5) for q in range(1, 6))
    rd = max(maxabs(ch.E(p + 1, q - 1) @ ch.Sp(p, q, stagger=False) - ch.Sp(p, q, stagger=False) @ ch.E(p, q))
             for p in range(5) for q in range(1, 6))
    check('control, S+ without its stagger (-1)^l: fails the Hamiltonian term, keeps the light', rh > 0 and rd == 0, f'{rh}, {rd}')
    rt = max(maxabs(ch.T(p, q) @ ch.C_spin4(p, q) @ ch.T(p, q).T - ch.C_eta4(q, p)) for p in range(6) for q in range(6))
    check('control, the transpose (no fold): does not carry C_spin to C_eta', rt > 0, f'{rt}')


# ------------------------------------------------------------------ (B) the components and their heights

def section_B(ch6):
    say('(B) the components of the blocks, XY N=6: dimensions and heights')
    for (p, q) in [(2, 2), (4, 4), (2, 4), (4, 2), (1, 3), (3, 3), (2, 3), (1, 2), (0, 3), (3, 0)]:
        P = parts(ch6, p, q)
        dims = {k: len(B[0]) for k, B in P.items()}
        pred = {k: predicted_dim(6, *k) for k in dims}
        window_ok = True
        ham = ch6.ham(p, q)
        for (e2, s2), B in P.items():
            Bn = np.array(B, dtype=object)
            support = [i for i in range(len(B)) if any(v != 0 for v in B[i])]
            ks = set(int(ham[i]) for i in support)
            window_ok &= ks == set(range(s2, 6 - e2 + 1, 2))
        check(f'block ({p},{q}): components ' + ', '.join(f'{label(*k)} {v}' for k, v in sorted(dims.items()))
              + f'; sum {sum(dims.values())} = {ch6.dim(p, q)}; each = sum_k C(N,k) m_k(j_spin) m_(N-k)(j_eta); '
              'each on exactly the heights 2 j_spin to N - 2 j_eta in steps of 2',
              dims == pred and sum(dims.values()) == ch6.dim(p, q) and window_ok)


# ------------------------------------------------------------------ (C) the fold returned to (2,2)

def section_C(ch6):
    say('(C) the fold returned to (2,2): G = Phi^dagger S+ R, (2,2) -> (2,4) -> (3,3) -> (2,2)')
    G = ch6.Phi(2, 2).T @ ch6.Sp(2, 4) @ ch6.R(2, 2)
    A, E = ch6.A(2, 2), ch6.E(2, 2)
    check('G commutes with the Hamiltonian term and anticommutes with the light plus sigma, so G followed by complex '
          'conjugation anticommutes with L + sigma on (2,2)', maxabs(G @ A - A @ G) == 0 and maxabs(G @ E + E @ G) == 0)
    P = parts(ch6, 2, 2)
    rk = flint.fmpz_mat(G.tolist()).rank()
    act = {}
    for key, B in P.items():
        GB = [[int(v) for v in row] for row in (G.astype(object)).dot(np.array(B, dtype=object)).tolist()]
        r = flint.fmpz_mat(GB).rank() if any(any(row) for row in GB) else 0
        land = [k2 for k2, B2 in P.items() if r and flint.fmpz_mat([a + b for a, b in zip(B2, GB)]).rank() == len(B2[0])]
        act[key] = (r, land)
    ok = (rk == 120 and act[(2, 2)] == (90, [(2, 2)]) and act[(4, 2)] == (15, [(2, 4)]) and act[(2, 4)] == (15, [(4, 2)])
          and all(act[k][0] == 0 for k in [(2, 0), (4, 0), (6, 0)]))
    check(f'rank G = {rk}; one-to-one on the component (1, 1) and into it; the components (2, 1) and (1, 2) exchanged; the components with j_spin = 0 annihilated',
          ok, ', '.join(f'{label(*k)}: rank {v[0]} into {[label(*x) for x in v[1]]}' for k, v in sorted(act.items())))


# ------------------------------------------------------------------ (D) one polynomial

def section_D(ch):
    say('(D) one polynomial: the component (1, 1) of three blocks, each restricted in its own basis (gamma = 1/1000)')
    mats = []
    for (p, q) in [(2, 2), (1, 3), (3, 3)]:
        B = parts(ch, p, q)[(2, 2)]
        mats.append((restrict(B, ch.s * ch.A(p, q)), restrict(B, ch.E(p, q))))
    c = charpoly_zi(mats)
    check('the component (1, 1) of the blocks (2,2), (1,3) and (3,3): one characteristic polynomial over Z[i], exactly',
          c[0] == c[1] == c[2], f'degree {len(c[0]) - 1}')
    mats = []
    for (p, q) in [(2, 2), (3, 3)]:
        B = parts(ch, p, q)[(2, 0)]
        mats.append((restrict(B, ch.s * ch.A(p, q)), restrict(B, ch.E(p, q))))
    c2 = charpoly_zi(mats)
    check('the component (1, 0) of the blocks (2,2) and (3,3), joined by Phi: one polynomial too',
          c2[0] == c2[1] and len(c2[0]) - 1 == 84, f'degree {len(c2[0]) - 1}')
    ch2 = Chain(6, g=[1] * 6, s=999)
    B22 = parts(ch, 2, 2)[(2, 2)]
    B13 = parts(ch2, 1, 3)[(2, 2)]
    c3 = charpoly_zi([(restrict(B22, ch.s * ch.A(2, 2)), restrict(B22, ch.E(2, 2))),
                      (restrict(B13, ch2.s * ch2.A(1, 3)), restrict(B13, ch2.E(1, 3)))])
    check('control: the component (1, 1) of the block (2,2) at gamma = 1/1000 against that of the block (1,3) at gamma = 1/999; '
          'the comparison tells them apart', c3[0] != c3[1])


# ------------------------------------------------------------------ (E) the line by component, gamma = 1/1000

READ_BLOCKS = [(0, 3), (1, 2), (2, 3), (1, 3), (2, 2), (3, 3)]


def counts_by_part(ch):
    per, seen = {}, {}
    for (p, q) in READ_BLOCKS:
        for k, v in part_counts(ch, p, q).items():
            per.setdefault(k, set()).add(v[1:])
            seen.setdefault(k, []).append((p, q))
    nblocks = {}
    for p in range(ch.n + 1):
        for q in range(ch.n + 1):
            for k in parts(ch, p, q):
                nblocks[k] = nblocks.get(k, 0) + 1
    return per, nblocks


def section_E(ch):
    say('(E) the line by component, XY N=6, gamma = 1/1000 (exact counts; one eigensolver reading, marked)')
    per, nblocks = counts_by_part(ch)
    say('  ' + '; '.join(f'{label(*k)}: on the line {sorted(v)[0][0]} in each of {nblocks[k]} blocks' for k, v in sorted(per.items())))
    same = all(len(v) == 1 for v in per.values())
    every_part = set(per) == set(nblocks)
    line = {k: next(iter(v))[0] for k, v in per.items()}
    eq = {k: c for k, c in line.items() if k[0] == k[1]}
    neq = {k: c for k, c in line.items() if k[0] != k[1]}
    check('the six blocks read hold every component of the lattice, and each component has one count in every block read', same and every_part)
    check('only the components with j_eta = j_spin hold modes on the line: (0, 0) 32, (1/2, 1/2) 40, (1, 1) 24, (3/2, 3/2) 20',
          eq == {(0, 0): 32, (1, 1): 40, (2, 2): 24, (3, 3): 20} and all(c == 0 for c in neq.values()))
    total = sum(line[k] * nblocks[k] for k in line)
    check(f'the line over the lattice, each component once in every block holding it: {total} = 32 + 4*40 + 9*24 + 16*20 = 728', total == 728)
    w13, w22 = whole_count(ch, 1, 3), whole_count(ch, 2, 2)
    check(f'whole blocks: (1,3) {w13[0]}, (2,2) {w22[0]} on the line', w13[0] == 24 and w22[0] == 24)
    prior = main_run_value(r'XY N=6 block \(1,3\), exact at gamma=1/1000: line (\d+) of its (\d+) zeros')
    check('second route: the committed run of centre_line_across_the_light.py counts (1,3) exactly at 24',
          prior is not None and int(prior[0]) == w13[0], f'{prior}')
    # each of the 24 alone at its frequency within the component (floats: the line read at the rounding floor
    # 100 eps ||L||, the separation read against it)
    A = ch.A(2, 2).astype(float)
    Lb = -1j * A + np.diag(ch.E(2, 2).diagonal().astype(float) / ch.s)     # L + sigma on (2,2)
    floor = 100 * np.finfo(float).eps * np.linalg.norm(Lb, 2)
    Q, _ = np.linalg.qr(np.array(parts(ch, 2, 2)[(2, 2)], dtype=float))
    ev = np.linalg.eigvals(Q.T @ Lb @ Q)
    on = ev[np.abs(ev.real) <= floor]
    gaps = [np.min(np.abs(np.delete(ev, np.argmin(np.abs(ev - w))).imag - w.imag)) for w in on]
    nearest_off = np.min(np.abs(ev.real)[np.abs(ev.real) > floor])
    check(f'eigensolver reading: the component (1, 1) of the block (2,2): {len(on)} at the rounding floor ({floor:.1e}), nothing else within ten floors (the next '
          f'real part {nearest_off:.1e}); each alone at its frequency in the component, the nearest other frequency {min(gaps):.3f} away',
          len(on) == 24 and nearest_off > 10 * floor and min(gaps) > 1e6 * floor)
    return line, nblocks


# ------------------------------------------------------------------ (F) across the light

# The couplings q* at which F89_PATH_K_DIABOLIC's census and exact count of (1,3) at N = 6 find a fold pair
# meeting on the line (the OpenArcs arc sideways_spin_ladder lists them). That page's knob is q = J/gamma in the
# book H = J (XX + YY), which is this page's, so gamma = 1/q*. Section (F) reads the list off that page's tables.
F89_PAGE = os.path.join(HERE, '..', 'experiments', 'spectral', 'F89_PATH_K_DIABOLIC.md')
FOLD_LINE_ROW = re.compile(r'\| R-(?:even|odd) \| ([0-9]+\.[0-9]+) \|.*fold pair on the line')


def f89_fold_line_loci():
    """the couplings of the rows of F89_PATH_K_DIABOLIC.md's (1,3) tables marked 'fold pair on the line'."""
    try:
        text = open(F89_PAGE, encoding='utf-8').read()
    except OSError:
        return None
    return [float(m.group(1)) for m in (FOLD_LINE_ROW.match(l) for l in text.splitlines()) if m]


FOLD_LINE_LOCI = [3.2608458, 3.0922209, 1.9567664, 1.5109958, 0.9184132, 0.7450837, 0.6400121, 0.6133162,
                  0.4630013, 0.4627729]
BETWEEN = [Fraction(7, 2), Fraction(317, 100), Fraction(5, 2), Fraction(17, 10), Fraction(6, 5), Fraction(4, 5),
           Fraction(69, 100), Fraction(627, 1000), Fraction(11, 20), Fraction(46288, 100000), Fraction(2, 5)]


def section_F():
    say('(F) across the light: (2,2) and (1,3) whole, and the components of (2,2) (exact)')
    pk_loci = f89_fold_line_loci()
    interleaved = all(sum(1 for l in FOLD_LINE_LOCI if float(BETWEEN[i + 1]) < l < float(BETWEEN[i])) == 1
                      for i in range(len(BETWEEN) - 1)) and min(FOLD_LINE_LOCI) > float(BETWEEN[-1]) \
        and max(FOLD_LINE_LOCI) < float(BETWEEN[0])
    grid = [Fraction(1, 1000)] + [1 / q for q in BETWEEN] + [Fraction(50)]
    seq, ok = [], True
    for g in grid:
        ch = Chain(6, g=[g.numerator] * 6, s=g.denominator)
        w13, w22 = whole_count(ch, 1, 3)[0], whole_count(ch, 2, 2)[0]
        pc = part_counts(ch, 2, 2)
        rest = sum(v[1] for k, v in pc.items() if k != (2, 2))
        ok &= (w13 == w22 == pc[(2, 2)][1] and rest == 0)
        seq.append(w22)
    steps = [b - a for a, b in zip(seq[1:-2], seq[2:-1])]
    check('the ten fold-line couplings, as the census and exact-count tables of F89_PATH_K_DIABOLIC.md list them, '
          'fall one into each gap between the test points q = ' + ', '.join(str(q) for q in BETWEEN),
          interleaved and pk_loci is not None and sorted(pk_loci) == sorted(FOLD_LINE_LOCI), f'read from that page: {pk_loci}')
    check(f'at gamma = 1/1000, at gamma = 1/q for those test points, and at 50: the blocks (2,2) = (1,3) = the component (1, 1) of (2,2) on the line, '
          f'the other components of (2,2) none; the count {seq}, moving by four across each fold-line coupling',
          ok and seq == [24, 24, 20, 16, 12, 16, 12, 8, 12, 8, 4, 0, 0] and all(abs(s) == 4 for s in steps), f'steps {steps}')
    ch = Chain(6, g=[50] * 6, s=1)
    per, nblocks = counts_by_part(ch)
    line = {k: next(iter(v))[0] for k, v in per.items()}
    total = sum(line[k] * nblocks[k] for k in line)
    nz = {label(*k): c for k, c in line.items() if c}
    prior = main_run_value(r'N=6 Delta=0: predicted (\d+) = measured at gamma \(50, 500\)')
    check(f'gamma = 50: on the line {nz}, every other component none; over the lattice {total} = 4*16 + 16*20, '
          'the committed run\'s strong-light count', all(len(v) == 1 for v in per.values())
          and line.get((1, 1)) == 16 and line.get((3, 3)) == 20 and sum(1 for c in line.values() if c) == 2
          and prior is not None and total == int(prior[0]) == 384, f'run: {prior}')


# ------------------------------------------------------------------ (G) weak-light zeros by component

def section_G(ch6, line):
    say('(G) the zeros of the weak-light compression by component, XY N=6, every block (floats, the criterion of '
        'centre_line_across_the_light.py)')
    zeros, largest_in, smallest_out = {}, 0.0, np.inf
    for p in range(7):
        for q in range(7):
            A = ch6.A(p, q).astype(float)
            K = (6 - 2 * ch6.ham(p, q)).astype(float)          # D + sigma at gamma = 1
            for key, B in parts(ch6, p, q).items():
                Q, _ = np.linalg.qr(np.array(B, dtype=float))
                w, V = np.linalg.eigh(Q.T @ A @ Q)
                Kr = Q.T @ (K[:, None] * Q)
                cuts = np.flatnonzero(np.diff(w) > 1e-8) + 1
                z = 0
                for grp in np.split(np.arange(len(w)), cuts):
                    P = V[:, grp]
                    e = np.linalg.eigvalsh(P.T @ Kr @ P)
                    z += int((np.abs(e) < 1e-9).sum())
                    if (np.abs(e) < 1e-9).any():
                        largest_in = max(largest_in, np.abs(e)[np.abs(e) < 1e-9].max())
                    if (np.abs(e) >= 1e-9).any():
                        smallest_out = min(smallest_out, np.abs(e)[np.abs(e) >= 1e-9].min())
                zeros.setdefault(key, set()).add(z)
    nb, blocks_of = {}, {}
    for p in range(7):
        for q in range(7):
            for k in parts(ch6, p, q):
                nb[k] = nb.get(k, 0) + 1
                blocks_of.setdefault(k, []).append((p, q))
    z = {k: next(iter(v)) for k, v in zeros.items()}
    tot = sum(z[k] * nb[k] for k in z)
    dep = {k: z[k] - line.get(k, 0) for k in z}
    prior = main_run_value(r'N=6 Delta=0: (\d+) zeros of P D P \+ sigma')
    check(f'zeros only in the components with j_eta = j_spin: {dict((label(*k), c) for k, c in z.items() if c)}; '
          f'over the lattice {tot}, the committed run\'s count; counted at most {largest_in:.1e}, the rest from {smallest_out:.2f}',
          all(len(v) == 1 for v in zeros.values()) and all(c == 0 for k, c in z.items() if k[0] != k[1])
          and z == {**{k: 0 for k in z}, (0, 0): 32, (1, 1): 68, (2, 2): 36, (3, 3): 20}
          and prior is not None and tot == int(prior[0]) == 948
          and largest_in < 1e-12 and smallest_out > 1e9 * largest_in)
    departures = sum(dep[k] * nb[k] for k in dep)
    # the departures by block: self-folded where the bra fold (q = N/2) or the ket fold (p = N/2) keeps the block
    split_sf = sum(dep[k] for k in dep for (p, q) in blocks_of[k] if 3 in (p, q))
    split_22 = sum(dep[k] for k in dep for (p, q) in blocks_of[k] if 3 not in (p, q) and {p, q} <= {2, 4})
    prior_split = main_run_value(r'of the 220 departures (\d+) sit in self-folded blocks and (\d+) in the four of the type')
    check(f'departures (zeros less the exact count at gamma = 1/1000): (1/2, 1/2) {dep[(1, 1)]} and (1, 1) {dep[(2, 2)]} per block, '
          f'4*{dep[(1, 1)]} + 9*{dep[(2, 2)]} = {departures}; counted by block, in self-folded blocks {split_sf}, in the type (2,2) {split_22}, the committed run\'s split',
          departures == 220 and dep[(1, 1)] == 28 and dep[(2, 2)] == 12 and split_sf == 172 and split_22 == 48
          and prior_split == ('172', '48')
          and all(dep[k] == 0 for k in dep if k not in [(1, 1), (2, 2)]))


# ------------------------------------------------------------------ (H) N = 4

def section_H():
    say('(H) N = 4 by component, every block (exact)')
    for g in (Fraction(1, 1000), Fraction(1, 10)):
        ch = Chain(4, g=[g.numerator] * 4, s=g.denominator)
        tl = tp = 0
        per = {}
        for p in range(5):
            for q in range(5):
                for k, v in part_counts(ch, p, q).items():
                    tl += v[1]
                    tp += v[2]
                    if v[1]:
                        per.setdefault(k, set()).add(v[1:])
        ok = (set(per) == {(0, 0), (1, 1), (2, 2)} and per[(0, 0)] == {(8, 0)} and per[(1, 1)] == {(8, 0)}
              and per[(2, 2)] == {(6, 2)} and tl == 94 and tp == 18)
        check(f'gamma = {g}: on the line {tl}, at the point {tp}; components holding them '
              + ', '.join(f'{label(*k)} {sorted(v)}' for k, v in sorted(per.items())), ok)
    prior = main_run_value(r'N=4 XY gamma=1/10 [^\n]*?: line (\d+), point (\d+)')
    check('second route: the committed run counts N=4 XY at gamma = 1/10 as 94 on the line and 18 at the point',
          prior is not None and prior == ('94', '18'), f'{prior}')


# ------------------------------------------------------------------ (I) odd N

def section_I():
    say('(I) odd N: 2 j_eta + 2 j_spin has the parity of N, so no component has equal spins; every block (exact)')
    for n, J, g in [(3, [2, 1], [1, 2, 3]), (5, [5, 5, 3, 1], [1, 3, 4, 5, 4])]:
        for ch, lab, uneq in [(Chain(n, g=[1] * n, s=1000), 'one common rate gamma = 1/1000', True),
                              (Chain(n, g=[1] * n, s=2), 'one common rate gamma = 1/2', True),
                              (Chain(n, J=J, g=g, s=10), f'couplings {J}, rates {g}/10', len(set(g)) > 1 and len(set(J)) > 1)]:
            tot = sum(whole_count(ch, p, q)[0] for p in range(n + 1) for q in range(n + 1))
            check(f'XY N={n}, {lab}: modes on the line in all blocks: {tot}', tot == 0 and uneq)


# ------------------------------------------------------------------ (J) unequal rates and couplings

def section_J():
    say('(J) unequal rates and couplings under weak light (rates 0.01 to 0.08, couplings 1 to 5), XY N=6 (exact)')
    rng = np.random.default_rng(5)
    for _ in range(2):
        J = [int(v) for v in rng.integers(1, 6, size=5)]
        g = [int(v) for v in rng.integers(1, 9, size=6)]
        ch = Chain(6, J=J, g=g, s=100)
        res = {(p, q): part_counts(ch, p, q) for (p, q) in [(1, 3), (2, 2), (1, 2), (2, 3)]}
        off = sum(v[1] for r in res.values() for k, v in r.items() if k[0] != k[1])
        on11 = (res[(1, 3)][(2, 2)][1], res[(2, 2)][(2, 2)][1])
        r33 = (res[(1, 2)][(3, 3)][1], res[(2, 3)][(3, 3)][1])
        r11 = res[(2, 3)][(1, 1)][1]
        check(f'couplings {J}, rates {g}/100, blocks (1,3), (2,2), (1,2), (2,3): on the line only in components with equal spins; '
              f'(1, 1) {on11[0]} in (1,3) and {on11[1]} in (2,2); (1/2, 1/2) {r11}; (3/2, 3/2) {r33[0]} of 20 in (1,2) and {r33[1]} in (2,3)',
              off == 0 and on11 == (24, 24) and r11 == 40 and r33 == (8, 8) and len(set(g)) > 1 and len(set(J)) > 1,
              '; '.join(f'({pq[0]},{pq[1]}): ' + ', '.join(f'{label(*k)} {v[1]}' for k, v in sorted(r.items()) if v[1]) for pq, r in res.items()))


def main():
    say('The centre line on the XY chain by the isotypic components of its two ladders (experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md)')
    section_A()
    ch6 = Chain(6)
    section_B(ch6)
    section_C(ch6)
    ch = Chain(6, g=[1] * 6, s=1000)
    section_D(ch)
    line, _ = section_E(ch)
    section_F()
    section_G(ch6, line)
    section_H()
    section_I()
    section_J()
    n_checks = sum(1 for s in LINES if s.startswith('  [PASS]') or s.startswith('  [FAIL]'))
    say(f'VERDICT: {"ALL PASS" if not FAILS else "FAIL"} ({n_checks - len(FAILS)}/{n_checks}), {time.time() - T0:.0f} s')
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES[:-1] + [LINES[-1].rsplit(',', 1)[0]]) + '\n')
    sys.exit(0 if not FAILS else 1)


if __name__ == '__main__':
    main()
