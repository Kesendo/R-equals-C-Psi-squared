"""The total-spin check, the dynamics behind it: starts that are NOT eigenstates of the couplings; per-nucleus reads beside the sum;
rates differing per nucleus; the qubit (spin-1/2) Heisenberg chain with equal depolarizing.
Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/total_spin_dynamics.py
"""
import numpy as np, scipy.linalg as sla
from total_spin_model import Iz, Ix, Iy, E4, superop_relax, kraus_from_superop, apply_local, embed, embed2, rate_Iz

u = 1 / 12
dt, steps = 0.05, 60
t = dt * np.arange(steps + 1)


def evolve(n, Js, gates, rho, readR=None, dev=(), d=4, nq_per=2):
    relaxes = [kraus_from_superop(sla.expm(superop_relax(J) * dt), 4) for J in Js] if d == 4 else Js
    qd = [2] * (nq_per * n)
    if readR is None:
        readR = np.eye(d ** n)
    Zs = [embed(Iz, k, n).diagonal().real for k in range(n)] if d == 4 else \
         [np.kron(np.kron(np.eye(2 ** k), np.diag([1, -1])), np.eye(2 ** (n - k - 1))).diagonal().real / 2 for k in range(n)]
    Mk = []
    for s in range(steps + 1):
        p = (readR.conj().T @ rho @ readR).diagonal().real
        Mk.append([p @ z for z in Zs])
        if s == steps:
            break
        for G in gates:
            rho = G @ rho @ G.conj().T
        for k in range(n):
            rho = apply_local(rho, relaxes[k], k, [d] * n)
        for ops in dev:
            for q in range(nq_per * n):
                rho = apply_local(rho, ops, q, qd)
    return np.array(Mk)


def coupl_gates(n, kind, rng, offs=None, qs=None):
    gates = []
    offs = rng.uniform(-1, 1, n) if offs is None else offs
    qs = rng.uniform(0.5, 2, n) if qs is None else qs
    for k in range(n):
        gates.append(sla.expm(-1j * dt * embed(offs[k] * Iz + qs[k] * (Iz @ Iz - 1.25 * E4), k, n)))
    for k in range(n - 1):
        c = rng.uniform(0.5, 1.5)
        if kind == "dipolar":
            H = c * (2 * embed2(Iz, Iz, k, k + 1, n) - embed2(Ix, Ix, k, k + 1, n) - embed2(Iy, Iy, k, k + 1, n))
        else:
            H = c * sum(embed2(A, A, k, k + 1, n) for A in (Ix, Iy, Iz))
        gates.append(sla.expm(-1j * dt * H))
    return gates


def product(states):
    psi = states[0]
    for s in states[1:]:
        psi = np.kron(psi, s)
    return np.outer(psi, psi.conj())


rng = np.random.default_rng(7)
r, _ = rate_Iz((u, u, u))
print("=== 1a. longitudinal, start |m_k> distinct per nucleus, secular dipolar coupling + splittings + offsets ===")
for n in (2, 3):
    ms = [0, 3, 1, 2][:n]  # m = 3/2, -3/2, 1/2, -1/2
    rho = product([np.eye(4)[i] for i in ms])
    Mk = evolve(n, [(u, u, u)] * n, coupl_gates(n, "dipolar", rng), rho)
    S = Mk.sum(1)
    print(f" n={n}: sum vs M0 e^-rt: {np.abs(S - S[0]*np.exp(-r*t)).max():.2e};",
          "per nucleus max |M_k - M_k(0)e^-rt|:", np.round(np.abs(Mk - Mk[0]*np.exp(-r*t)[:, None]).max(0), 3))

print("=== 1b. transverse, isotropic: q=0, one offset, Heisenberg; nuclei start along random directions ===")
for n in (2, 3):
    om = 2.0
    sts = []
    for k in range(n):
        th, ph = rng.uniform(0, np.pi), rng.uniform(0, 2 * np.pi)
        sts.append(sla.expm(-1j * ph * Iz) @ sla.expm(-1j * th * Iy) @ np.eye(4)[0])
    rho = product(sts)
    R = sla.expm(-1j * np.pi / 2 * Iy)
    Rall = R
    for _ in range(n - 1):
        Rall = np.kron(Rall, R)
    X0 = np.real(np.trace(rho @ sum(embed(Ix, k, n) for k in range(n))))
    Y0 = np.real(np.trace(rho @ sum(embed(Iy, k, n) for k in range(n))))
    xk0 = [np.real(np.trace(rho @ embed(Ix, k, n))) for k in range(n)]
    yk0 = [np.real(np.trace(rho @ embed(Iy, k, n))) for k in range(n)]
    Mk = evolve(n, [(u, u, u)] * n, coupl_gates(n, "heis", rng, offs=np.full(n, om), qs=np.zeros(n)), rho, readR=Rall)
    S = Mk.sum(1)
    pred = np.exp(-r * t) * (X0 * np.cos(om * t) - Y0 * np.sin(om * t))
    predk = np.array([np.exp(-r * t) * (xk0[k] * np.cos(om * t) - yk0[k] * np.sin(om * t)) for k in range(n)]).T
    print(f" n={n}: sum vs prediction: {np.abs(S - pred).max():.2e}; per nucleus max |M_k - free precession|:",
          np.round(np.abs(Mk - predk).max(0), 3))

print("=== 3a. rates differ per nucleus (each extreme narrowing), dipolar, start distinct m ===")
for n in (2, 3):
    Js = [(u * f, u * f, u * f) for f in (1.0, 1.3, 0.8)[:n]]
    rho = product([np.eye(4)[i] for i in [0, 3, 1][:n]])
    gates = coupl_gates(n, "dipolar", rng)
    Mk = evolve(n, Js, gates, rho)
    rs = [rate_Iz(J)[0] for J in Js]
    pred_free = sum(Mk[0, k] * np.exp(-rs[k] * t) for k in range(n))
    print(f" n={n}: sum vs sum of each nucleus's own exponential (no exchange): {np.abs(Mk.sum(1) - pred_free).max():.3e}")
    Mk0 = evolve(n, Js, coupl_gates(n, "dipolar", np.random.default_rng(0)) [:n], rho)  # couplings removed
    print(f"       same with couplings removed: {np.abs(Mk0.sum(1) - pred_free).max():.3e}")

print("=== 3b. qubit Heisenberg chain, equal depolarizing on every site, start |0> and |+> on alternate sites ===")
X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1])
for n in (3, 4, 5):
    g = 0.5  # depolarizing L(rho) = (g/3)(X rho X + Y rho Y + Z rho Z - 3 rho): each Pauli decays at 4g/3
    ops1 = [np.eye(2), X, Y, Z]
    S1 = sum((g if i else -3 * g) * np.kron(P, P.conj()) for i, P in enumerate(ops1)) / 3
    kr = kraus_from_superop(sla.expm(S1 * dt), 2)
    def site(P, k): return np.kron(np.kron(np.eye(2 ** k), P), np.eye(2 ** (n - k - 1)))
    H = sum(rng.uniform(0.5, 1.5) * sum(site(P, k) @ site(P, k + 1) for P in (X, Y, Z)) for k in range(n - 1)) / 4
    Ug = sla.expm(-1j * dt * H)
    sts = [np.array([1, 0]) if k % 2 == 0 else np.array([1, 1]) / np.sqrt(2) for k in range(n)]
    psi = sts[0]
    for s_ in sts[1:]:
        psi = np.kron(psi, s_)
    rho = np.outer(psi, psi.conj())
    Ztot = sum(site(Z, k) for k in range(n)); Xtot = sum(site(X, k) for k in range(n))
    rate = 4 * g / 3
    zs, xs, zk = [], [], []
    for s in range(steps + 1):
        zs.append(np.real(np.trace(rho @ Ztot))); xs.append(np.real(np.trace(rho @ Xtot)))
        zk.append([np.real(np.trace(rho @ site(Z, k))) for k in range(n)])
        if s == steps: break
        rho = Ug @ rho @ Ug.conj().T
        for k in range(n):
            rho = apply_local(rho, kr, k, [2] * n)
    zs, xs, zk = map(np.array, (zs, xs, zk))
    print(f" n={n}: Z_tot dev {np.abs(zs - zs[0]*np.exp(-rate*t)).max():.2e}, X_tot dev {np.abs(xs - xs[0]*np.exp(-rate*t)).max():.2e},",
          "per site max |Z_k - Z_k(0)e^-rt|:", np.round(np.abs(zk - zk[0]*np.exp(-rate*t)[:, None]).max(0), 3))
