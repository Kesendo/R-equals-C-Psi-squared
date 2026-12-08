"""Model library for the total-spin check: does <I_z,tot> of n coupled spin-3/2 nuclei serve as a simulation check whose signal grows with n?

Model (built from spin matrices, no string encoding): quadrupolar Redfield relaxation per nucleus,
  L_k(rho) = -sum_m J_|m| [T2m^dag, [T2m, rho]],
H = offsets + splittings q_k (I_z^2 - 5/4) + secular dipolar couplings d (2 IzSz - IxSx - IySy) (+ optional Ising).
Circuit: per step, Trotter gates (each conserving I_z,tot), then exact relaxation channel exp(L_k dt) per nucleus,
then device noise per qubit (encoding m = 3/2, 1/2, -1/2, -3/2 <-> |00>, |01>, |10>, |11>).
Check statistic: z(t) = (M(t) - M0 e^{-r t}) / (shot noise of I_z,tot at S shots), r = the programmed rate.
run_vector: the transverse case, I_x,tot of nuclei under isotropic Heisenberg coupling and one offset, from m_x = +3/2.
"""
import numpy as np, scipy.linalg as sla, argparse, itertools

I32 = 1.5
m = np.array([1.5, 0.5, -0.5, -1.5])
Iz = np.diag(m)
Ip = np.zeros((4, 4))
for i in range(1, 4):
    Ip[i - 1, i] = np.sqrt(I32 * (I32 + 1) - m[i] * (m[i] + 1))
Im = Ip.T
Ix, Iy = (Ip + Im) / 2, (Ip - Im) / 2j
E4 = np.eye(4)
T2 = {0: (3 * Iz @ Iz - I32 * (I32 + 1) * E4) / np.sqrt(6),
      1: -(Iz @ Ip + Ip @ Iz) / 2, -1: (Iz @ Im + Im @ Iz) / 2,
      2: Ip @ Ip / 2, -2: Im @ Im / 2}


def superop_relax(J):
    """16x16 superoperator (row-major vec) of one nucleus's relaxation, J = (J0, J1, J2)."""
    def comm(A):  # rho -> [A, rho]
        return np.kron(A, E4) - np.kron(E4, A.T)
    Ls = np.zeros((16, 16), complex)
    for q, T in T2.items():
        Ls -= J[abs(q)] * comm(T.conj().T) @ comm(T)
    return Ls


def kraus_from_superop(S, d):
    # Choi (row-major vec convention): S[(a,b),(c,d)] = <a|K|c><b|K*|d> summed
    C = S.reshape(d, d, d, d).transpose(0, 2, 1, 3).reshape(d * d, d * d)
    w, V = np.linalg.eigh((C + C.conj().T) / 2)
    ks = []
    for wi, v in zip(w, V.T):
        if wi > 1e-14:
            ks.append(np.sqrt(wi) * v.reshape(d, d))
    assert w.min() > -1e-10, w.min()
    return ks


def apply_local(rho, ops, site, dims):
    """rho as full matrix; ops Kraus list acting on subsystem `site` of dims."""
    n = len(dims)
    D = int(np.prod(dims))
    r = rho.reshape(dims + dims)
    out = np.zeros_like(r)
    for K in ops:
        t = np.tensordot(K, r, axes=([1], [site]))
        t = np.moveaxis(t, 0, site)
        t = np.tensordot(t, K.conj(), axes=([n + site], [1]))
        t = np.moveaxis(t, -1, n + site)
        out += t
    return out.reshape(D, D)


def embed(op, k, n):
    mats = [E4] * n
    mats[k] = op
    out = mats[0]
    for M in mats[1:]:
        out = np.kron(out, M)
    return out


def embed2(A, B, k, l, n):
    mats = [E4] * n
    mats[k], mats[l] = A, B
    out = mats[0]
    for M in mats[1:]:
        out = np.kron(out, M)
    return out


def run(n, J, steps, dt, rng, dev_t1=0.0, dev_phi=0.0, dev_flip=0.0, x_err=0.0, d_scale=1.0, ising_err=0.0, seed_h=0):
    rh = np.random.default_rng(seed_h)
    offs = rh.uniform(-1, 1, n)
    qs = rh.uniform(0.5, 2, n)
    ds = rh.uniform(0.5, 1.5, max(n - 1, 0))
    gates = []
    for k in range(n):
        gates.append(sla.expm(-1j * dt * embed(offs[k] * Iz + qs[k] * (Iz @ Iz - 1.25 * E4), k, n)))
    for k in range(n - 1):
        Hd = d_scale * ds[k] * (2 * embed2(Iz, Iz, k, k + 1, n) - embed2(Ix, Ix, k, k + 1, n) - embed2(Iy, Iy, k, k + 1, n))
        if ising_err:
            Hd = Hd + ising_err * embed2(Iz, Iz, k, k + 1, n)
        gates.append(sla.expm(-1j * dt * Hd))
    relax = kraus_from_superop(sla.expm(superop_relax(J) * dt), 4)
    qdims = [2] * (2 * n)
    dev = []
    if dev_t1:
        p = 1 - np.exp(-dev_t1 * dt)
        dev.append([np.array([[1, 0], [0, np.sqrt(1 - p)]]), np.array([[0, np.sqrt(p)], [0, 0]])])
    if dev_phi:
        p = (1 - np.exp(-2 * dev_phi * dt)) / 2
        dev.append([np.sqrt(1 - p) * np.eye(2), np.sqrt(p) * np.diag([1, -1])])
    if dev_flip:
        p = (1 - np.exp(-2 * dev_flip * dt)) / 2
        dev.append([np.sqrt(1 - p) * np.eye(2), np.sqrt(p) * np.array([[0, 1], [1, 0]])])
    if x_err:
        c, s = np.cos(x_err / 2), np.sin(x_err / 2)
        dev.append([np.array([[c, -1j * s], [-1j * s, c]])])
    D = 4 ** n
    rho = np.zeros((D, D), complex)
    rho[0, 0] = 1.0  # every nucleus at m = +3/2
    IzT = sum(embed(Iz, k, n) for k in range(n)).diagonal().real
    Ms, Vs = [], []
    for s in range(steps + 1):
        p = rho.diagonal().real
        M = p @ IzT
        Ms.append(M)
        Vs.append(p @ IzT ** 2 - M ** 2)
        if s == steps:
            break
        for G in gates:
            rho = G @ rho @ G.conj().T
        for k in range(n):
            rho = apply_local(rho, relax, k, [4] * n)
        for ops in dev:
            for q in range(2 * n):
                rho = apply_local(rho, ops, q, qdims)
    return np.array(Ms), np.array(Vs)


def rate_Iz(J):
    S = superop_relax(J)
    v = (S.conj().T @ Iz.reshape(16))  # adjoint on vec(Iz): Heisenberg picture
    # adjoint superop in row-major vec: L^dag = S^dag
    c = (v @ Iz.reshape(16).conj()) / (Iz.reshape(16) @ Iz.reshape(16))
    res = np.linalg.norm(v - c * Iz.reshape(16))
    return -c.real, res



def run_vector(n, J, steps, dt, omega=2.0, zrot=0.0, dev_t1=0.0, dev_phi=0.0, dev_flip=0.0, c_scale=1.0, shift_err=0.0, q_err=0.0, seed_h=0):
    """Isotropic liquid: q = 0, one offset omega for every nucleus, Heisenberg (J) couplings I_k . I_l on a chain.
    Start: every nucleus at m_x = +3/2. Read: <I_x,tot> through a per-nucleus rotation before Z readout.
    Prediction, on J0 = J2 with r the I_x rate: (3n/2) cos(omega t) e^{-r t}."""
    rh = np.random.default_rng(seed_h)
    cs = rh.uniform(0.5, 1.5, max(n - 1, 0))
    R = sla.expm(-1j * np.pi / 2 * Iy)
    assert np.allclose(R @ Iz @ R.conj().T, Ix)
    gates = []
    for k in range(n):
        Hk = (omega + (shift_err if k == 0 else 0.0)) * Iz + (q_err * (Iz @ Iz - 1.25 * E4) if k == 0 else 0)
        gates.append(sla.expm(-1j * dt * embed(Hk, k, n)))
    for k in range(n - 1):
        Hc = c_scale * cs[k] * sum(embed2(A, A, k, k + 1, n) for A in (Ix, Iy, Iz))
        gates.append(sla.expm(-1j * dt * Hc))
    relax = kraus_from_superop(sla.expm(superop_relax(J) * dt), 4)
    qdims = [2] * (2 * n)
    dev = []
    if dev_t1:
        p = 1 - np.exp(-dev_t1 * dt)
        dev.append([np.array([[1, 0], [0, np.sqrt(1 - p)]]), np.array([[0, np.sqrt(p)], [0, 0]])])
    if dev_phi:
        p = (1 - np.exp(-2 * dev_phi * dt)) / 2
        dev.append([np.sqrt(1 - p) * np.eye(2), np.sqrt(p) * np.diag([1, -1])])
    if dev_flip:
        p = (1 - np.exp(-2 * dev_flip * dt)) / 2
        dev.append([np.sqrt(1 - p) * np.eye(2), np.sqrt(p) * np.array([[0, 1], [1, 0]])])
    if zrot:
        dev.append([np.diag([np.exp(-0.5j * zrot), np.exp(0.5j * zrot)])])
    psi1 = R[:, 0]
    psi = psi1
    for _ in range(n - 1):
        psi = np.kron(psi, psi1)
    rho = np.outer(psi, psi.conj())
    Rall = R
    for _ in range(n - 1):
        Rall = np.kron(Rall, R)
    IzT = sum(embed(Iz, k, n) for k in range(n)).diagonal().real
    Ms, Vs = [], []
    for s in range(steps + 1):
        p = (Rall.conj().T @ rho @ Rall).diagonal().real  # rotate x -> z, read Z
        M = p @ IzT
        Ms.append(M)
        Vs.append(p @ IzT ** 2 - M ** 2)
        if s == steps:
            break
        for G in gates:
            rho = G @ rho @ G.conj().T
        for k in range(n):
            rho = apply_local(rho, relax, k, [4] * n)
        for ops in dev:
            for q in range(2 * n):
                rho = apply_local(rho, ops, q, qdims)
    return np.array(Ms), np.array(Vs)
