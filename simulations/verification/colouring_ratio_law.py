"""Colouring ratio <XXX>/<YYY> on an N=3 Heisenberg chain by direct Lindblad integration.
Checks: (1) local T1/T2 with random per-site values -> ratio <XXX>/<YYY> constant to machine precision;
(2) which disturbances move it; (3) what readout error does to it.
"""
import numpy as np
from scipy.linalg import expm

I2 = np.eye(2); X = np.array([[0,1],[1,0]],complex); Y = np.array([[0,-1j],[1j,0]]); Z = np.diag([1,-1]).astype(complex)
SM = np.array([[0,1],[0,0]],complex)  # |0><1| lowering (|1> excited)
N = 3; d = 2**N

def op(o, k):
    m = np.array([[1]],complex)
    for j in range(N):
        m = np.kron(m, o if j == k else I2)
    return m
def string(letters):
    m = np.array([[1]],complex)
    for c in letters:
        m = np.kron(m, {'I':I2,'X':X,'Y':Y,'Z':Z}[c])
    return m

def liouvillian(H, jumps):
    Id = np.eye(d)
    L = -1j*(np.kron(H, Id) - np.kron(Id, H.T))
    for c in jumps:
        cd = c.conj().T @ c
        L += np.kron(c, c.conj()) - 0.5*np.kron(cd, Id) - 0.5*np.kron(Id, cd.T)
    return L  # row-major vec: vec(A rho B) = kron(A, B.T) vec(rho)

rng = np.random.default_rng(7)
J = 1.0
H0 = sum(J*(op(P,k)@op(P,k+1)) for k in range(N-1) for P in (X,Y,Z))
T1 = rng.uniform(20, 40, N); T2 = np.array([rng.uniform(0.6, 1.6)*t for t in T1])
T2 = np.minimum(T2, 2*T1)
def local_jumps():
    js = []
    for k in range(N):
        g1 = 1/T1[k]; gphi = 1/T2[k] - 1/(2*T1[k])
        js.append(np.sqrt(g1)*op(SM,k))
        js.append(np.sqrt(gphi/2)*op(Z,k))
    return js

# initial state: product, each qubit on the equator at phase pi/5 -> <XXX>, <YYY> both nonzero
phi = np.pi/5
q = np.array([1, np.exp(1j*phi)])/np.sqrt(2)
psi = q
for _ in range(N-1): psi = np.kron(psi, q)
rho0 = np.outer(psi, psi.conj())

W1, W2 = string('XXX'), string('YYY')
ts = np.linspace(0, 30, 31)
def run(H, jumps):
    L = liouvillian(H, jumps)
    out = []
    for t in ts:
        r = (expm(L*t) @ rho0.reshape(-1)).reshape(d, d)
        out.append((np.trace(W1@r).real, np.trace(W2@r).real, r))
    return out

def report(name, out, readout=None):
    w1 = np.array([o[0] for o in out]); w2 = np.array([o[1] for o in out])
    ratio = w1/w2
    print(f"{name:42s} ratio range [{ratio.min():.9f}, {ratio.max():.9f}]  spread {ratio.max()-ratio.min():.2e}  <XXX>(30)={w1[-1]:.4f}")

base = run(H0, local_jumps()); report("local T1/T2, random per site", base)
report("  (expected  cot^3 phi = %.9f)" % (np.cos(phi)/np.sin(phi))**3, base)
report("+ detuning 0.02 on site 0", run(H0 + 0.01*op(Z,0), local_jumps()))
report("+ drive bleed 0.02 X on site 1", run(H0 + 0.01*op(X,1), local_jumps()))
report("+ coherent ZZ 0.05 on 0-1", run(H0 + 0.05*op(Z,0)@op(Z,1), local_jumps()))
report("+ ZX crosstalk 0.02 on 0-1", run(H0 + 0.01*op(Z,0)@op(X,1), local_jumps()))
corr = local_jumps() + [np.sqrt(0.01)*(op(Z,0)+op(Z,1))]
report("+ correlated Z dephasing on 0,1", run(H0, corr))
report("+ XXZ anisotropy (Delta=0.7, still symmetric)", run(sum(J*(op(X,k)@op(X,k+1)+op(Y,k)@op(Y,k+1)+0.7*op(Z,k)@op(Z,k+1)) for k in range(N-1)), local_jumps()))
report("+ uniform Z field 0.02 (commutes with H)", run(H0 + 0.01*sum(op(Z,k) for k in range(N)), local_jumps()))

# readout: asymmetric assignment error per qubit (p(1|0)=e0, p(0|1)=e1), measuring in X or Y basis after rotation
print("\nreadout error (asymmetric, per qubit) on the base run:")
e0 = rng.uniform(0.005, 0.02, N); e1 = rng.uniform(0.01, 0.04, N)
def noisy_string(r, basis):
    # rotate to Z basis, read probabilities, apply assignment matrix per qubit, compute parity
    Hd = np.array([[1,1],[1,-1]])/np.sqrt(2); Sd = np.diag([1,-1j])
    U1 = Hd if basis == 'X' else Hd@Sd
    U = U1
    for _ in range(N-1): U = np.kron(U, U1)
    p = np.real(np.diag(U@r@U.conj().T))
    for k in range(N):
        A = np.array([[1-e0[k], e1[k]],[e0[k], 1-e1[k]]])
        p = p.reshape([2]*N); p = np.moveaxis(np.tensordot(A, p, axes=([1],[k])), 0, k).reshape(-1)
    par = np.array([(-1)**bin(i).count('1') for i in range(d)])
    return p @ par
w1 = np.array([noisy_string(o[2], 'X') for o in base]); w2 = np.array([noisy_string(o[2], 'Y') for o in base])
ratio = w1/w2
for i in (0, 5, 10, 20, 30):
    print(f"  t={ts[i]:4.0f}  <XXX>={w1[i]:+.5f}  <YYY>={w2[i]:+.5f}  ratio={ratio[i]:.6f}")
