"""The coherence between the vacuum and one excitation as a check: it sees a uniform error of the hopping with a
deviation that keeps its size once the chain is longer than a reach the light sets (up to 32 sites read), and local
errors within that reach.

Start |+> on site 0 and |0> on every other site. Brickwork Trotter steps of an open chain (bond gates
exp(-i theta J_b (XX + YY + Delta_b ZZ)), layer 1 the bonds (0,1), (2,3), ..., layer 2 the bonds (1,2), ...), then
Z light at loss l per step on every site; read <X_j> and <Y_j> on every site. The gates conserve the number of
excitations and Z dephasing and T1 do not raise it, so the state stays in span{|vacuum>, |1_j>} and the density
matrix lives in n + 1 dimensions, exactly. A check against the full 2^n density matrix at n = 4 is printed first.

The deviation of an erroneous run from the programmed one, in units of the shot noise at 1e4 shots per basis, is
printed against n: the largest |z| over steps 1..20, sites and the two bases (noise-free), the 95 % point of the
largest of as many values of noise alone, the share of 20000 runs with unit noise added (independent per site)
that cross it, and the largest |z| when one common rate and one common phase per step are fitted freely.

Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/one_excitation_coherence.py
"""
import numpy as np
from functools import reduce
import scipy.linalg as sla

theta, ell, K, shots = 0.25, 0.10, 20, 1e4


def bond_gate(n, a, b, th, delta):
    """exp(-i th (XX + YY + delta ZZ)) on the bond (a, b), in the basis |vac>, |1_0>, ..., |1_{n-1}>."""
    U = np.eye(n + 1, dtype=complex) * np.exp(-1j * th * delta)      # the pair in |00>: ZZ = +1, XX + YY = 0
    c, s, ph = np.cos(2 * th), np.sin(2 * th), np.exp(1j * th * delta)
    U[np.ix_([a + 1, b + 1], [a + 1, b + 1])] = ph * np.array([[c, -1j * s], [-1j * s, c]])   # ZZ = -1, XX+YY = 2 hop
    return U


def run(n, J=None, delta=None, extra_light=None, t1=None, zphase=0.0, steps=K):
    J = np.ones(n - 1) if J is None else J
    delta = np.ones(n - 1) if delta is None else delta
    light = np.full(n, ell) + (0.0 if extra_light is None else extra_light)
    t1 = np.zeros(n) if t1 is None else t1
    U = np.eye(n + 1, dtype=complex)
    for layer in (range(0, n - 1, 2), range(1, n - 1, 2)):
        for b in layer:
            U = bond_gate(n, b, b + 1, theta * J[b], delta[b]) @ U
    psi = np.zeros(n + 1, complex); psi[0] = psi[1] = 1 / np.sqrt(2)
    rho = np.outer(psi, psi.conj())
    occ = np.zeros((n + 1, n)); occ[np.arange(1, n + 1), np.arange(n)] = 1
    mask = np.exp(-(np.abs(occ[:, None, :] - occ[None, :, :]) * light).sum(-1))   # each disagreeing site charges its loss
    out = []
    for s in range(steps + 1):
        out.append(np.concatenate([2 * rho[1:, 0].real, 2 * rho[1:, 0].imag]))   # <X_j>, <Y_j>
        if s == steps:
            break
        rho = mask * (U @ rho @ U.conj().T)
        if zphase:   # a device Z phase on every site: each excitation turns against the vacuum
            ph = np.exp(-1j * zphase * occ.sum(1))
            rho = ph[:, None] * rho * ph[None, :].conj()
        for q in np.nonzero(t1)[0]:
            p, i = t1[q], q + 1
            new = rho.copy()
            new[0, 0] += p * rho[i, i]
            new[i, :] *= np.sqrt(1 - p); new[:, i] *= np.sqrt(1 - p); new[i, i] = (1 - p) * rho[i, i]
            rho = new
    return np.array(out)


def full_check(n=4):
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0, -1.0]).astype(complex)
    I2 = np.eye(2)
    emb = lambda o, k: reduce(np.kron, [o if j == k else I2 for j in range(n)])
    J = np.array([1.0, 1.0, 1.05]); dl = np.array([1.0, 1.05, 1.0]); t1 = np.array([0.01, 0.0, 0.02, 0.0])
    U = np.eye(2 ** n, dtype=complex)
    for layer in ([0, 2], [1]):
        for b in layer:
            U = sla.expm(-1j * theta * J[b] * (emb(X, b) @ emb(X, b + 1) + emb(Y, b) @ emb(Y, b + 1)
                                               + dl[b] * emb(Z, b) @ emb(Z, b + 1))) @ U
    psi = reduce(np.kron, [np.array([1, 1]) / np.sqrt(2)] + [np.array([1, 0])] * (n - 1))
    rho = np.outer(psi, psi.conj())
    out = []
    for s in range(K + 1):
        out.append([np.trace(rho @ emb(X, j)).real for j in range(n)] + [np.trace(rho @ emb(Y, j)).real for j in range(n)])
        rho = U @ rho @ U.conj().T
        for q in range(n):
            p = (1 - np.exp(-ell)) / 2
            rho = (1 - p) * rho + p * emb(Z, q) @ rho @ emb(Z, q)
            if t1[q]:
                A0 = emb(np.array([[1, 0], [0, np.sqrt(1 - t1[q])]]), q); A1 = emb(np.array([[0, np.sqrt(t1[q])], [0, 0]]), q)
                rho = A0 @ rho @ A0.conj().T + A1 @ rho @ A1.conj().T
    full = np.array(out); sub = run(n, J=J, delta=dl, t1=t1)
    return np.abs(full[:, :n] - sub[:, :n]).max(), np.abs(full[:, n:] - sub[:, n:]).max()


def freed(M, P):
    """Largest |z| when one common rate and one common phase per step are fitted freely (they commute with the
    motion inside the room): the programmed coherences times e^(-(r + i w) k), grid then refinement."""
    from scipy.optimize import minimize
    n = P.shape[1] // 2
    c = P[:, :n] + 1j * P[:, n:]
    k = np.arange(P.shape[0])[:, None]
    def zmax(p):
        cf = c * np.exp(-(p[0] + 1j * p[1]) * k)
        Q = np.concatenate([cf.real, cf.imag], axis=1)
        return np.max(np.abs(M - Q)[1:] / np.sqrt(np.clip(1 - Q ** 2, 1e-12, None)[1:] / shots))
    grid = min(((zmax((r, w)), r, w) for r in np.linspace(-0.03, 0.05, 33) for w in np.linspace(-0.1, 0.1, 81)))
    return minimize(zmax, grid[1:], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-9}).fun


def zstat(M, P):
    z = (M - P)[1:] / np.sqrt(np.clip(1 - P ** 2, 1e-12, None)[1:] / shots)
    m = z.size
    null95 = np.quantile(np.abs(np.random.default_rng(0).standard_normal((20000, m))).max(1), 0.95)
    share = np.mean(np.abs(z.ravel() + np.random.default_rng(1).standard_normal((20000, m))).max(1) > null95)
    return np.abs(z).max(), null95, share


if __name__ == "__main__":
    dx, dy = full_check()
    print(f"against the full 2^4 density matrix (XXZ bonds, T1 on two sites, light): <X_j> {dx:.1e}, <Y_j> {dy:.1e}")
    print(f"theta {theta}, light {ell} per step, {K} steps, {shots:.0e} shots per basis; start |+> on site 0, |0> elsewhere")
    print("  n | error                                      | max z | null 95 % | share crossing | max z, rate and phase freed")
    rng = np.random.default_rng(4)
    for n in (4, 6, 8, 12, 16, 24, 32):
        P = run(n)
        cases = [("bond (2,3) 5 % strong", dict(J=np.where(np.arange(n - 1) == 2, 1.05, 1.0))),
                 ("every bond 5 % strong", dict(J=np.full(n - 1, 1.05))),
                 ("ZZ 5 % strong on every bond (XXZ)", dict(delta=np.full(n - 1, 1.05))),
                 ("hopping 5 % strong on every bond, ZZ kept", dict(J=np.full(n - 1, 1.05), delta=np.full(n - 1, 1 / 1.05))),
                 ("middle bond 5 % strong", dict(J=np.where(np.arange(n - 1) == n // 2 - 1, 1.05, 1.0))),
                 ("device Z phase 0.01 per step, every site", dict(zphase=0.01)),
                 ("device dephasing 0.01 per step, every site", dict(extra_light=np.full(n, 0.01))),
                 ("device dephasing 0.005 to 0.02 per step", dict(extra_light=rng.uniform(0.005, 0.02, n))),
                 ("T1 0.01 per step, every site", dict(t1=np.full(n, 0.01)))]
        for name, kw in cases:
            M = run(n, **kw)
            z, nl, sh = zstat(M, P)
            print(f"  {n:2d} | {name:42s} | {z:5.2f} | {nl:9.2f} | {sh:14.2f} | {freed(M, P):.2f}")
