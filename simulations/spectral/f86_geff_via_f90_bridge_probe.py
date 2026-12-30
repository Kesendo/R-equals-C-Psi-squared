"""What F89's closed form for the locked modes says about F86's response per bond.

F89 gives the weight of each locked mode of the uniform chain in closed form,

    sigma_n = P_k(y_n) / [D_k * N^2 * (N-1)],   y_n = 4 cos(pi n / (k+2)),   k = N - 1 bonds.

y_n is a pure number: neither the coupling J nor a bond enters. F86's K_b(Q, t) is the derivative
of the signal of the same block with respect to ONE bond's coupling (F90 joins the two). So one may
hope to reach K_b, and through it g_eff, by differentiating the closed form. This script reads from
the block why that gives nothing:

  (1) sigma_n read from the block is the closed form at every J. A locked vector is an eigenvector
      of the light and of the hops, each by itself, so the ratio of the two cannot move it. The
      derivative of sigma_n in J is zero.
  (2) Its derivatives in the single bonds add up to zero and are in general not zero: they differ
      from bond to bond at N = 4, 6, 7, 8 (at N = 5 all four vanish). They are built from matrix
      elements <v_n | M_b | v_n'> between DIFFERENT modes, and the closed form, a statement about
      one mode of the uniform chain, holds none of them.
  (3) K_b differs from bond to bond as well: the table at Q = 1.5, N = 4 to 8.

That is an argument about what the closed form contains. Whether K_b or g_eff has a closed form of
its own is not decided by it.

Runs in under a minute; exit code 1 if a check fails.
"""

from __future__ import annotations

import sys
from itertools import combinations

import numpy as np

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

failures = []


def check(ok, text):
    print(("PASS  " if ok else "FAIL  ") + text)
    if not ok:
        failures.append(text)


# F89UnifiedFaClosedFormClaim.PathPolynomial: coefficients of P_k (lowest first) and D_k
PATH_POLY_TABLE = {
    3: ([47, 14], 9),
    4: ([25, 10], 4),
    5: ([129, 82, 13], 25),
    6: ([80, 72, 17], 18),
    7: ([382, 292, 130, 21], 98),
}


def s_2_anti_orbit(k: int) -> list[int]:
    """The locked modes' indices n = 2, 4, ..., 2*floor((k+1)/2)."""
    return list(range(2, k + 2, 2))


def y_n(k: int, n: int) -> float:
    """The locked mode's frequency in units of J: its level is -2 gamma + i y_n J. A pure number."""
    return 4.0 * np.cos(np.pi * n / (k + 2))


def sigma_n_closed(k: int, n: int, N: int) -> float:
    coefs, D = PATH_POLY_TABLE[k]
    return sum(c * y_n(k, n) ** i for i, c in enumerate(coefs)) / (D * N * N * (N - 1))


def build_se_de_full(J: float, gamma: float, n_block: int):
    de_pairs = list(combinations(range(n_block), 2))
    basis = [(i, jk) for i in range(n_block) for jk in de_pairs]
    n = len(basis)
    M_SE = np.zeros((n_block, n_block))
    for a in range(n_block):
        for b in range(n_block):
            if abs(a - b) == 1:
                M_SE[a, b] = 2 * J
    M_DE = np.zeros((len(de_pairs), len(de_pairs)))
    for idx, (j, kk) in enumerate(de_pairs):
        for new_j in [j - 1, j + 1]:
            if 0 <= new_j < n_block and new_j != kk:
                np_ = tuple(sorted([new_j, kk]))
                if abs(new_j - j) == 1 and np_ in de_pairs:
                    M_DE[de_pairs.index(np_), idx] += 2 * J
        for new_k in [kk - 1, kk + 1]:
            if 0 <= new_k < n_block and new_k != j:
                np_ = tuple(sorted([j, new_k]))
                if abs(new_k - kk) == 1 and np_ in de_pairs:
                    M_DE[de_pairs.index(np_), idx] += 2 * J
    L = np.zeros((n, n), dtype=complex)
    for idx, (i, jk) in enumerate(basis):
        for i2 in range(n_block):
            if M_SE[i2, i] != 0:
                L[basis.index((i2, jk)), idx] += -1j * M_SE[i2, i]
        jk_idx = de_pairs.index(jk)
        for jk2_idx in range(len(de_pairs)):
            if M_DE[jk_idx, jk2_idx] != 0:
                jk2 = de_pairs[jk2_idx]
                L[basis.index((i, jk2)), idx] += 1j * M_DE[jk_idx, jk2_idx]
        L[idx, idx] += -2 * gamma if i in jk else -6 * gamma
    return L, basis, de_pairs


def build_per_bond_M(b_bond: int, n_block: int, basis, de_pairs):
    n = len(basis)
    M_SE_b = np.zeros((n_block, n_block))
    M_SE_b[b_bond, b_bond + 1] = 2.0
    M_SE_b[b_bond + 1, b_bond] = 2.0
    M_DE_b = np.zeros((len(de_pairs), len(de_pairs)))
    for idx, (j, kk) in enumerate(de_pairs):
        if j == b_bond and b_bond + 1 != kk:
            np_ = tuple(sorted([b_bond + 1, kk]))
            if np_ in de_pairs:
                M_DE_b[de_pairs.index(np_), idx] += 2.0
        if j == b_bond + 1 and b_bond != kk:
            np_ = tuple(sorted([b_bond, kk]))
            if np_ in de_pairs:
                M_DE_b[de_pairs.index(np_), idx] += 2.0
        if kk == b_bond and b_bond + 1 != j:
            np_ = tuple(sorted([j, b_bond + 1]))
            if np_ in de_pairs:
                M_DE_b[de_pairs.index(np_), idx] += 2.0
        if kk == b_bond + 1 and b_bond != j:
            np_ = tuple(sorted([j, b_bond]))
            if np_ in de_pairs:
                M_DE_b[de_pairs.index(np_), idx] += 2.0
    M_b = np.zeros((n, n), dtype=complex)
    for idx, (i, jk) in enumerate(basis):
        for i2 in range(n_block):
            if M_SE_b[i2, i] != 0:
                M_b[basis.index((i2, jk)), idx] += -1j * M_SE_b[i2, i]
        jk_idx = de_pairs.index(jk)
        for jk2_idx in range(len(de_pairs)):
            if M_DE_b[jk_idx, jk2_idx] != 0:
                jk2 = de_pairs[jk2_idx]
                M_b[basis.index((i, jk2)), idx] += 1j * M_DE_b[jk_idx, jk2_idx]
    return M_b


def compute_kb_at_peak(q: float, gamma: float, n_block: int, b_bond: int):
    """|dS/dJ_b| at t = 1/(4*gamma), S = |W rho(t)|^2, by the spectral Duhamel sum. J = q * gamma is
    F89's coupling, half of F86's: q = Q/2."""
    J = q * gamma
    L, basis, de_pairs = build_se_de_full(J, gamma, n_block)
    n = len(basis)
    M_b = build_per_bond_M(b_bond, n_block, basis, de_pairs)
    eigvals, R = np.linalg.eig(L)
    Rinv = np.linalg.inv(R)
    pre = np.sqrt(2 / (n_block * n_block * (n_block - 1)))
    probe = np.full(n, pre / 2, dtype=complex)
    w = np.zeros((n_block, n), dtype=float)
    for idx, (i, jk) in enumerate(basis):
        for l in jk:
            if l == i:
                continue
            other = jk[1] if jk[0] == l else jk[0]
            if other == i:
                w[l, idx] = 1.0
    c0 = Rinv @ probe
    X_b = Rinv @ M_b @ R
    t = 1.0 / (4.0 * gamma)
    expLam = np.exp(eigvals * t)
    iMat = np.zeros((n, n), dtype=complex)
    for r in range(n):
        for cc in range(n):
            diff = eigvals[cc] - eigvals[r]
            if abs(diff) > 1e-10:
                iMat[r, cc] = (expLam[cc] - expLam[r]) / diff
            else:
                iMat[r, cc] = t * expLam[r]
    fbC0 = np.einsum("rc,rc,c->r", X_b, iMat, c0)
    rho_t = R @ (expLam * c0)
    drho = R @ fbC0
    rho_proj = w @ rho_t
    drho_proj = w @ drho
    inner = np.sum(np.conj(rho_proj) * drho_proj)
    return abs(2.0 * inner.real)


def reduction(n_block, basis):
    """W: which entry of the block feeds the one-site coherence of which site."""
    w = np.zeros((n_block, len(basis)))
    for idx, (i, jk) in enumerate(basis):
        if i in jk:
            w[jk[0] + jk[1] - i, idx] = 1.0
    return w


def start(n_block, n):
    return np.full(n, np.sqrt(2 / (n_block * n_block * (n_block - 1))) / 2, dtype=complex)


def signal(L, n_block, basis, t):
    """S(t) = |W rho(t)|^2 from the block itself."""
    lam, R = np.linalg.eig(L)
    rho = R @ (np.exp(lam * t) * np.linalg.solve(R, start(n_block, len(basis))))
    return float((abs(reduction(n_block, basis) @ rho) ** 2).sum())


class Locked:
    """The locked modes of the uniform chain, read from the block at one coupling."""

    def __init__(self, k, J, gamma):
        self.k, self.N, self.gamma, self.J = k, k + 1, gamma, J
        self.L, self.basis, self.de_pairs = build_se_de_full(J, gamma, self.N)
        self.w = reduction(self.N, self.basis)
        self.rho0 = start(self.N, len(self.basis))
        self.lam, self.R = np.linalg.eig(self.L)
        self.Rinv = np.linalg.inv(self.R)

    def index(self, n):
        gap = abs(self.lam - (-2 * self.gamma + 1j * y_n(self.k, n) * self.J))
        order = np.argsort(gap)
        assert gap[order[0]] < 1e-9 < gap[order[1]], "a locked level is not alone"
        return order[0]

    def sigma(self, n):
        i = self.index(n)
        return float((abs(self.w @ self.R[:, i] * (self.Rinv[i] @ self.rho0)) ** 2).sum())

    def d_sigma(self, n, M):
        """First-order change of sigma_n under L -> L + h M, summed over the other modes."""
        i = self.index(n)
        X = self.Rinv @ M @ self.R
        c = self.Rinv @ self.rho0
        gap = self.lam[i] - self.lam
        gap[i] = np.inf
        change = self.R @ (X[:, i] / gap * c[i]) + self.R[:, i] * (X[i] / gap @ c)
        now = self.R[:, i] * c[i]
        return float(2 * np.vdot(self.w @ now, self.w @ change).real)


def main():
    gamma = 0.05
    print("(1) sigma_n read from the block at four couplings, against the closed form")
    for k in PATH_POLY_TABLE:
        N, worst, apart = k + 1, 0.0, 0.0
        for J in (0.075, 0.3, 1.0, 2.0):
            m = Locked(k, J, gamma)
            light = np.array([-2 * gamma if i in jk else -6 * gamma for i, jk in m.basis])
            for n in s_2_anti_orbit(k):
                worst = max(worst, abs(m.sigma(n) / sigma_n_closed(k, n, N) - 1))
                v = m.R[:, m.index(n)]
                apart = max(apart, np.linalg.norm(light * v + 2 * gamma * v) / gamma)
        print(f"   N = {N}: largest relative deviation {worst:.1e}; a locked vector is off the light's level -2 gamma by {apart:.1e} gamma")
        check(worst < 1e-9, f"N = {N}: sigma_n is the closed form at J = 0.075, 0.3, 1 and 2, with y_n free of J")
        check(apart < 1e-9, f"N = {N}: each locked vector is an eigenvector of the light by itself, hence of the hops by themselves")

    print()
    print("(2) the derivatives of sigma_n in the single bonds, J = 1, in units of 1/[D_k N^2 (N-1)]")
    for k in PATH_POLY_TABLE:
        N = k + 1
        m = Locked(k, 1.0, gamma)
        scale = PATH_POLY_TABLE[k][1] * N * N * (N - 1)
        bonds = [build_per_bond_M(b, N, m.basis, m.de_pairs) for b in range(k)]
        sums, spreads = [], []
        for n in s_2_anti_orbit(k):
            row = [scale * m.d_sigma(n, M) for M in bonds]
            weight = scale * m.sigma(n)
            sums.append(abs(sum(row)) / weight)
            spreads.append((max(row) - min(row)) / weight)
            print(f"   N = {N}, n = {n}: " + ", ".join(f"{x:.4f}" if abs(x) > 1e-9 else "0" for x in row) + f"   (sigma_n itself: {weight:.4f})")
        check(max(sums) < 1e-9, f"N = {N}: the derivatives add up to zero over the bonds")
        if N == 5:
            check(max(spreads) < 1e-9, "N = 5: each of them vanishes")
        else:
            check(min(spreads) > 0.1, f"N = {N}: they differ from bond to bond")
    k, h = 3, 1e-4
    m = Locked(k, 1.0, gamma)
    M = build_per_bond_M(0, 4, m.basis, m.de_pairs)
    ends = []
    for s in (h, -h):
        c = Locked(k, 1.0, gamma)
        c.lam, c.R = np.linalg.eig(c.L + s * M)
        c.Rinv = np.linalg.inv(c.R)
        i = np.argmin(abs(c.lam - (-2 * gamma + 1j * y_n(k, 2))))
        ends.append(float((abs(c.w @ c.R[:, i] * (c.Rinv[i] @ c.rho0)) ** 2).sum()))
    direct = (ends[0] - ends[1]) / (2 * h)
    check(abs(direct / m.d_sigma(2, M) - 1) < 1e-5, "N = 4, n = 2, first bond: a finite step in the bond gives the same derivative")

    print()
    print("(3) F86's K_b at Q = 1.5 (q = 0.75) and t = 1/(4 gamma), per unit of F89's J")
    q, t = 0.75, 1 / (4 * gamma)
    for N in range(4, 9):
        row = [compute_kb_at_peak(q, gamma, N, b) for b in range(N - 1)]
        print(f"   N = {N}: " + ", ".join(f"{x:.5f}" for x in row) + f"   largest over smallest {max(row) / min(row):.1f}")
        L, basis, de_pairs = build_se_de_full(q * gamma, gamma, N)
        step = 1e-6
        by_step = [abs(signal(L + step * M, N, basis, t) - signal(L - step * M, N, basis, t)) / (2 * step)
                   for M in (build_per_bond_M(b, N, basis, de_pairs) for b in range(N - 1))]
        check(max(abs(a / b - 1) for a, b in zip(row, by_step)) < 1e-5, f"N = {N}: a finite step in each bond gives the same K_b")
        check(max(row) / min(row) > 1.3, f"N = {N}: K_b differs from bond to bond")

    print()
    print("ALL CHECKS PASS" if not failures else f"{len(failures)} CHECK(S) FAILED")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
