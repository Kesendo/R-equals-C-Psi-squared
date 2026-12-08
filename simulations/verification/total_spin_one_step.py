"""The total-spin check, one step exact: does a device error BEND the law's form, or only change its parameters?

Exact Heisenberg-picture test of one full Trotter step: build the step's superoperator S on the full space,
apply its adjoint to the observable(s) O, and decompose S^dag(O) by least squares on a span: {O..., 1} for the
spin-3/2 readings, and for the qubit chain also the whole vector span {X_tot, Y_tot, Z_tot, 1}. A residual off the
span bends the form; a coefficient change with zero residual changes the law's parameters (rate, constant term,
frequency, axis, the balance of the two transverse rates), which only the comparison with the PROGRAMMED map can see in full.

Sections: two spin-3/2 nuclei (four qubits, dt = 0.05) longitudinal and transverse; the qubit Heisenberg chain
(four qubits) under the house's uniform Z dephasing; the single-nucleus conditions J1 = J2 and J0 = J2;
non-uniform device noise; the Z rotation's angle; the vector span; correlated dephasing along Z or X; errors on
one bit of each nucleus; collective amplitude damping; a ring of four with the noise as one layer against the
noise after each bond gate on that gate's two qubits.
Page: experiments/verification/THE_TOTAL_SPIN_AS_A_CHECK.md

  python simulations/verification/total_spin_one_step.py
"""
import numpy as np, scipy.linalg as sla
from total_spin_model import Iz, Ix, Iy, E4, superop_relax, kraus_from_superop, apply_local, embed, embed2

X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2)


def kraus_dev(kind, rate, dt):
    if kind == "t1":
        p = 1 - np.exp(-rate * dt)
        return [np.array([[1, 0], [0, np.sqrt(1 - p)]]), np.array([[0, np.sqrt(p)], [0, 0]])]
    if kind in ("phi", "flip", "yflip"):
        p = (1 - np.exp(-2 * rate * dt)) / 2
        P = {"phi": Z, "flip": X, "yflip": Y}[kind]
        return [np.sqrt(1 - p) * I2, np.sqrt(p) * P]
    if kind == "zrot":
        return [np.diag([np.exp(-0.5j * rate), np.exp(0.5j * rate)])]
    if kind == "xrot":
        c, s = np.cos(rate / 2), np.sin(rate / 2)
        return [np.array([[c, -1j * s], [-1j * s, c]])]
    raise ValueError(kind)


def step_superop(apply_step, D):
    S = np.zeros((D * D, D * D), complex)
    for a in range(D):
        for b in range(D):
            E = np.zeros((D, D), complex); E[a, b] = 1
            S[:, a * D + b] = apply_step(E).reshape(-1)
    return S


def adjoint_apply(S, O):
    D = O.shape[0]
    # <A, S(B)> = Tr(A^dag S(B)); adjoint: S^dag(A) with vec row-major: vec(S^dag(A)) = S^H vec(A)
    return (S.conj().T @ O.reshape(-1)).reshape(D, D)


def decompose(Sd_list, basis):
    """Least squares of each S^dag(O_i) on basis (Hilbert-Schmidt); return coefficient matrix and residual norms."""
    B = np.array([b.reshape(-1) for b in basis]).T
    coeffs, res = [], []
    for M in Sd_list:
        c, *_ = np.linalg.lstsq(B, M.reshape(-1), rcond=None)
        coeffs.append(c)
        res.append(np.linalg.norm(M.reshape(-1) - B @ c) / np.linalg.norm(M.reshape(-1)))
    return np.array(coeffs), np.array(res)


# ---------- spin-3/2 nuclei, two of them (four qubits) ----------
n = 2
D = 4 ** n
dt = 0.05
u = 1 / 12
rh = np.random.default_rng(0)
offs, qs, ds = rh.uniform(-1, 1, n), rh.uniform(0.5, 2, n), rh.uniform(0.5, 1.5, n - 1)
IzT = sum(embed(Iz, k, n) for k in range(n))
IxT = sum(embed(Ix, k, n) for k in range(n))
IyT = sum(embed(Iy, k, n) for k in range(n))
Id = np.eye(D)


def make_step(gates, J, dev, dev_sites=None):
    relax = kraus_from_superop(sla.expm(superop_relax(J) * dt), 4)
    qd = [2] * (2 * n)
    sites = range(2 * n) if dev_sites is None else dev_sites

    def f(rho):
        for G in gates:
            rho = G @ rho @ G.conj().T
        for k in range(n):
            rho = apply_local(rho, relax, k, [4] * n)
        for ops in dev:
            for q in sites:
                rho = apply_local(rho, ops, q, qd)
        return rho
    return f


long_gates = [sla.expm(-1j * dt * embed(offs[k] * Iz + qs[k] * (Iz @ Iz - 1.25 * E4), k, n)) for k in range(n)]
long_gates += [sla.expm(-1j * dt * ds[k] * (2 * embed2(Iz, Iz, k, k + 1, n) - embed2(Ix, Ix, k, k + 1, n)
                                          - embed2(Iy, Iy, k, k + 1, n))) for k in range(n - 1)]
om = 2.0
vec_gates = [sla.expm(-1j * dt * embed(om * Iz, k, n)) for k in range(n)]
vec_gates += [sla.expm(-1j * dt * ds[k] * sum(embed2(A, A, k, k + 1, n) for A in (Ix, Iy, Iz))) for k in range(n - 1)]

J = (u, u, u)
print("=== spin-3/2, two nuclei, exact one-step Heisenberg picture ===")
print("programmed per-step factor e^{-r dt} =", np.exp(-1 * dt))
cases = [("model only", []), ("device T1 0.01", [kraus_dev("t1", 0.01, dt)]), ("device dephasing 0.01", [kraus_dev("phi", 0.01, dt)]),
         ("device X flip 0.01", [kraus_dev("flip", 0.01, dt)]), ("device Z rotation -0.005", [kraus_dev("zrot", -0.005, dt)]),
         ("device X over-rotation 0.005", [kraus_dev("xrot", 0.005, dt)])]
print("\n-- longitudinal: O = I_z,tot, basis {I_z,tot, 1}")
for name, dev in cases:
    S = step_superop(make_step(long_gates, J, dev), D)
    c, r = decompose([adjoint_apply(S, IzT)], [IzT, Id])
    _, rv = decompose([adjoint_apply(S, IzT)], [IxT, IyT, IzT, Id])
    print(f"  {name:32s} coeff on I_z,tot {c[0,0].real:.10f}  on 1 {c[0,1].real:+.2e}   residual off span {r[0]:.2e}"
          f"   off {{I_x,tot, I_y,tot, I_z,tot, 1}} {rv[0]:.2e}")
print("\n-- transverse: O = (I_x,tot, I_y,tot), basis {I_x,tot, I_y,tot, 1}")
for name, dev in cases:
    S = step_superop(make_step(vec_gates, J, dev), D)
    c, r = decompose([adjoint_apply(S, IxT), adjoint_apply(S, IyT)], [IxT, IyT, Id])
    ev = np.linalg.eigvals(c[:, :2].T)
    print(f"  {name:32s} |eig| of 2x2 block {np.abs(ev).round(10)}  residual off span {r.max():.2e}")

# ---------- qubit Heisenberg chain under the house's uniform Z dephasing ----------
print("\n=== qubit Heisenberg chain, model = uniform Z dephasing gamma (the house's setting) ===")
N = 4
Dq = 2 ** N


def emb(op, k):
    out = np.array([[1.0]])
    for j in range(N):
        out = np.kron(out, op if j == k else I2)
    return out


def emb2(A, k, l):
    out = np.array([[1.0]])
    for j in range(N):
        out = np.kron(out, A if j in (k, l) else I2)
    return out


Js = rh.uniform(0.5, 1.5, N - 1)
hz = 0.7
qgates = [sla.expm(-1j * dt * hz * emb(Z, k)) for k in range(N)]
qgates += [sla.expm(-1j * dt * Js[k] * sum(emb2(P, k, k + 1) for P in (X, Y, Z))) for k in range(N - 1)]
XT, YT, ZT = (sum(emb(P, k) for k in range(N)) for P in (X, Y, Z))
Idq = np.eye(Dq)
gam = 0.5


def qstep(model, devlist, dev_sites=None):
    sites = range(N) if dev_sites is None else dev_sites

    def f(rho):
        for G in qgates:
            rho = G @ rho @ G.conj().T
        for q in range(N):
            rho = apply_local(rho, model, q, [2] * N)
        for ops in devlist:
            for q in sites:
                rho = apply_local(rho, ops, q, [2] * N)
        return rho
    return f


zdeph = kraus_dev("phi", gam, dt)
print("Z dephasing gamma: X, Y per step factor predicted e^{-2 gamma dt} =", np.exp(-2 * gam * dt))
S2 = sum(emb2(P, k, l) for P in (X, Y, Z) for k in range(N) for l in range(k + 1, N))
qcases = [("model only", [], None), ("device T1 0.01 uniform", [kraus_dev("t1", 0.01, dt)], None),
          ("device dephasing 0.01 uniform", [kraus_dev("phi", 0.01, dt)], None),
          ("device X flip 0.01 uniform", [kraus_dev("flip", 0.01, dt)], None),
          ("device Z rotation -0.005 uniform", [kraus_dev("zrot", -0.005, dt)], None),
          ("device dephasing 0.01 on qubit 0 only", [kraus_dev("phi", 0.01, dt)], [0])]
for name, dev, sites in qcases:
    S = step_superop(qstep(zdeph, dev, sites), Dq)
    cz, rz = decompose([adjoint_apply(S, ZT)], [ZT, Idq])
    cv, rv = decompose([adjoint_apply(S, XT), adjoint_apply(S, YT)], [XT, YT, Idq])
    ev = np.abs(np.linalg.eigvals(cv[:, :2].T))
    cs, rs = decompose([adjoint_apply(S, S2)], [S2, Idq])
    print(f"  {name:38s} Z_tot: coeff {cz[0,0].real:.8f} offset {cz[0,1].real:+.1e} res {rz[0]:.1e} | (X,Y)_tot |eig| {ev.round(8)} res {rv.max():.1e}"
          f" | S^2 pair sum res {rs[0]:.1e}")


# ---------- the transverse condition, non-uniform device noise, the phase of a Z rotation ----------

def single_rates(J):
    S = superop_relax(J)
    out = {}
    for name, O in (("Iz", Iz), ("Ix", Ix)):
        v = S.conj().T @ O.reshape(16)
        c = (v @ O.reshape(16).conj()) / (O.reshape(16) @ O.reshape(16).conj())
        out[name] = (-c.real, np.linalg.norm(v - c * O.reshape(16)))
    return out

print("\n=== the transverse condition, non-uniform device noise, the phase of a Z rotation ===")
print("single nucleus: rate and residual of I_z, I_x as eigenoperators of the Redfield adjoint")
for J in [(1,1,1),(1,2,1),(2,1,2),(1,1,0.6),(2,1,1),(1,2,2)]:
    r = single_rates(J)
    print(f"  J={J}: Iz rate {r['Iz'][0]:.4f} res {r['Iz'][1]:.1e} | Ix rate {r['Ix'][0]:.4f} res {r['Ix'][1]:.1e}")

u = 1/12
print("\ntransverse two nuclei, model only, J = (1,2,1)*u and (2,1,2)*u (J0 = J2 != J1):")
for J in [(u,2*u,u),(2*u,u,2*u)]:
    S = step_superop(make_step(vec_gates, J, []), D)
    c, r = decompose([adjoint_apply(S, IxT), adjoint_apply(S, IyT)], [IxT, IyT, Id])
    print(f"  J/u={tuple(round(x/u,2) for x in J)}: |eig| {np.abs(np.linalg.eigvals(c[:, :2].T)).round(10)} residual {r.max():.2e}")

print("\nlongitudinal two nuclei, NON-uniform device T1: qubit 2k at 0.01, qubit 2k+1 at 0.02 (each its own Kraus)")
J = (u,u,u)
dt = dt
def make_nonuni(gates, J):
    relax = kraus_from_superop(sla.expm(superop_relax(J)*dt), 4)
    k1, k2 = kraus_dev("t1", 0.01, dt), kraus_dev("t1", 0.02, dt)
    def f(rho):
        for G in gates: rho = G @ rho @ G.conj().T
        for k in range(n): rho = apply_local(rho, relax, k, [4]*n)
        for q in range(2*n): rho = apply_local(rho, k1 if q % 2 == 0 else k2, q, [2]*(2*n))
        return rho
    return f
S = step_superop(make_nonuni(long_gates, J), D)
c, r = decompose([adjoint_apply(S, IzT)], [IzT, Id])
print(f"  coeff {c[0,0].real:.10f} residual off span {r[0]:.2e}")
print("  same rates on the two NUCLEI but differing nucleus to nucleus (nucleus 0 both qubits 0.01, nucleus 1 both 0.02):")
def make_nuc(gates, J):
    relax = kraus_from_superop(sla.expm(superop_relax(J)*dt), 4)
    k1, k2 = kraus_dev("t1", 0.01, dt), kraus_dev("t1", 0.02, dt)
    def f(rho):
        for G in gates: rho = G @ rho @ G.conj().T
        for k in range(n): rho = apply_local(rho, relax, k, [4]*n)
        for q in range(2*n): rho = apply_local(rho, k1 if q < 2 else k2, q, [2]*(2*n))
        return rho
    return f
S = step_superop(make_nuc(long_gates, J), D)
c, r = decompose([adjoint_apply(S, IzT)], [IzT, Id])
print(f"  coeff {c[0,0].real:.10f} residual off span {r[0]:.2e}")

print("\nqubit chain: angle of the (X,Y)_tot block per step (programmed: 2*hz*dt =", 2*hz*dt, ")")
for name, dev in [("model only", []), ("device Z rotation -0.005", [kraus_dev("zrot", -0.005, dt)])]:
    S = step_superop(qstep(zdeph, dev), Dq)
    cv, rv = decompose([adjoint_apply(S, XT), adjoint_apply(S, YT)], [XT, YT, Idq])
    ev = np.linalg.eigvals(cv[:, :2].T)
    print(f"  {name:28s} |angle| {np.abs(np.angle(ev)).max():.8f} |eig| {np.abs(ev).max():.10f} res {rv.max():.1e}")


# ---------- the qubit chain read as a vector: every step maps span{S_x, S_y, S_z, 1} into itself? ----------
print("\nqubit chain, the whole vector span {X_tot, Y_tot, Z_tot, 1}: residual off it, and off each component's own span")
for name, dev, sites in [("device X over-rotation 0.005 uniform", [kraus_dev("xrot", 0.005, dt)], None),
                         ("device T1 0.01 uniform", [kraus_dev("t1", 0.01, dt)], None),
                         ("device X over-rotation 0.005 on qubit 0 only", [kraus_dev("xrot", 0.005, dt)], [0])]:
    S = step_superop(qstep(zdeph, dev, sites), Dq)
    imgs = [adjoint_apply(S, O) for O in (XT, YT, ZT)]
    _, rall = decompose(imgs, [XT, YT, ZT, Idq])
    _, rx = decompose(imgs[:2], [XT, YT, Idq])
    _, rz = decompose(imgs[2:], [ZT, Idq])
    print(f"  {name:44s} off the vector span {rall.max():.1e} | off (X,Y) span {rx.max():.1e} | off Z span {rz.max():.1e}")

# ---------- correlated dephasing along one axis: covariances drop out of the weight-one sums ----------
print("\nqubit chain, correlated dephasing along Z or X (uniform variance 0.01, covariance c on every pair) as the device's extra light")
for axis, P_ax in (("Z", Z), ("X", X)):
  for cov in (0.0, 0.008, -0.003):
    C = np.full((N, N), cov) + np.eye(N) * (0.01 - cov)
    Zs = [emb(P_ax, k) for k in range(N)]
    E = np.eye(Dq)
    Lc = np.zeros((Dq * Dq, Dq * Dq), complex)
    for k in range(N):
        for l in range(N):
            if C[k, l] == 0:
                continue
            ZZ = Zs[l] @ Zs[k]
            Lc += C[k, l] * (np.kron(Zs[k], Zs[l].T) - 0.5 * np.kron(ZZ, E) - 0.5 * np.kron(E, ZZ.T))
    Sc = sla.expm(Lc * dt)
    def withcorr(rho, f=qstep(zdeph, [])):
        return (Sc @ f(rho).reshape(-1)).reshape(Dq, Dq)
    S = step_superop(withcorr, Dq)
    cv, rv = decompose([adjoint_apply(S, XT), adjoint_apply(S, YT)], [XT, YT, Idq])
    print(f"  axis {axis}, covariance {cov:+.3f}: (X,Y)_tot |eig| {np.abs(np.linalg.eigvals(cv[:, :2].T)).max():.10f} residual {rv.max():.1e}")


# ---------- which qubit errors keep the encoded transverse law: the high bit, the low bit, a rotation of the spin ----------
print("\nspin-3/2 transverse, errors on one bit of every nucleus, and Z rotations that are or are not a rotation of the spin")
J = (u, u, u)


def make_step_ops(gates, J, per_qubit):
    """per_qubit: list over the 2n qubits of a Kraus list (or None)."""
    relax = kraus_from_superop(sla.expm(superop_relax(J) * dt), 4)

    def f(rho):
        for G in gates:
            rho = G @ rho @ G.conj().T
        for k in range(n):
            rho = apply_local(rho, relax, k, [4] * n)
        for q, ops in enumerate(per_qubit):
            if ops is not None:
                rho = apply_local(rho, ops, q, [2] * (2 * n))
        return rho
    return f


ph = kraus_dev("phi", 0.01, dt)
cases_bits = [("dephasing 0.01 on the high bit of each nucleus", [ph if q % 2 == 0 else None for q in range(2 * n)]),
              ("dephasing 0.01 on the low bit of each nucleus", [ph if q % 2 == 1 else None for q in range(2 * n)]),
              ("Z rotation -0.005 on both bits (no rotation of the spin)", [kraus_dev("zrot", -0.005, dt)] * (2 * n)),
              ("Z rotation -0.010 high, -0.005 low (exp(-i phi I_z))",
               [kraus_dev("zrot", -0.010 if q % 2 == 0 else -0.005, dt) for q in range(2 * n)])]
for name, per_q in cases_bits:
    S = step_superop(make_step_ops(vec_gates, J, per_q), D)
    c, r = decompose([adjoint_apply(S, IxT), adjoint_apply(S, IyT)], [IxT, IyT, Id])
    ev = np.linalg.eigvals(c[:, :2].T)
    print(f"  {name:58s} |eig| {np.abs(ev).max():.10f} angle {np.abs(np.angle(ev)).max():.6f} residual {r.max():.1e}")

# ---------- correlated noise that is not Z covariance: collective amplitude damping D[S^-] ----------
print("\nqubit chain, collective amplitude damping D[sum_k sigma^-_k] at 0.01 as the device's extra light")
sm = np.array([[0, 1], [0, 0]], complex)
Sm = sum(emb(sm, k) for k in range(N))
Eq = np.eye(Dq)
Lcol = 0.01 * (np.kron(Sm, Sm.conj()) - 0.5 * np.kron(Sm.conj().T @ Sm, Eq) - 0.5 * np.kron(Eq, (Sm.conj().T @ Sm).T))
Scol = sla.expm(Lcol * dt)
S = step_superop(lambda rho, f=qstep(zdeph, []): (Scol @ f(rho).reshape(-1)).reshape(Dq, Dq), Dq)
_, rall = decompose([adjoint_apply(S, O) for O in (XT, YT, ZT)], [XT, YT, ZT, Idq])
print(f"  residual off the vector span (S_x, S_y, S_z, 1): {rall.max():.1e}")

# ---------- where the noise acts: a full layer against noise placed after each bond gate on its two qubits ----------
print("\nqubit ring of four, noise as a full layer per step against noise after each bond gate on that gate's two qubits")
print("(every qubit sits in two bonds and gets half the rate after each, so each qubit receives the same noise per step)")
rbonds = [(0, 1), (1, 2), (2, 3), (3, 0)]
rJs = np.random.default_rng(3).uniform(0.5, 1.5, len(rbonds))
rfield = [sla.expm(-1j * dt * hz * emb(Z, k)) for k in range(N)]
rbond_gates = [sla.expm(-1j * dt * Jb * sum(emb2(P, a, b) for P in (X, Y, Z))) for (a, b), Jb in zip(rbonds, rJs)]


def ring_step(light_local, dev_rate, dev_local):
    half_light, full_light = kraus_dev("phi", gam / 2, dt), kraus_dev("phi", gam, dt)
    half_dev, full_dev = kraus_dev("phi", dev_rate / 2, dt), kraus_dev("phi", dev_rate, dt)

    def f(rho):
        for G in rfield:
            rho = G @ rho @ G.conj().T
        for G, (a, b) in zip(rbond_gates, rbonds):
            rho = G @ rho @ G.conj().T
            for q in (a, b):
                if light_local:
                    rho = apply_local(rho, half_light, q, [2] * N)
                if dev_rate and dev_local:
                    rho = apply_local(rho, half_dev, q, [2] * N)
        for q in range(N):
            if not light_local:
                rho = apply_local(rho, full_light, q, [2] * N)
            if dev_rate and not dev_local:
                rho = apply_local(rho, full_dev, q, [2] * N)
        return rho
    return f


for name, args in [("light as a layer, no device noise", (False, 0.0, False)),
                   ("light after each bond gate", (True, 0.0, False)),
                   ("light as a layer, device dephasing 0.01 as a layer", (False, 0.01, False)),
                   ("light as a layer, device dephasing 0.01 after each bond gate", (False, 0.01, True))]:
    S = step_superop(ring_step(*args), Dq)
    _, rall = decompose([adjoint_apply(S, O) for O in (XT, YT, ZT)], [XT, YT, ZT, Idq])
    print(f"  {name:62s} residual off (S_x, S_y, S_z, 1): {rall.max():.1e}")
