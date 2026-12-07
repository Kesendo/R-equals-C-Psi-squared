"""Second route for the full-weight law in the model of arXiv:2609.16108 (XYZ chain, sigma^- on every site,
first-order Trotter, dissipation by a Stinespring step per site: controlled-Ry(theta) system -> ancilla,
CNOT ancilla -> system, ancilla reset, theta = 2 asin(sqrt(1 - exp(-gamma dt)))).
Claim checked: every bond gate commutes with X^L and Y^L and the damping maps X -> sqrt(1-p) X, so
<X^L>_n = <X^L>_0 * exp(-L*gamma*n*dt/2) exactly, at any (Jx, Jy), Trotter error included.
Periodic chain L = 4; each site's damping is applied as the two Kraus operators read off the dilation unitary
(ancilla in |0>, traced out after the step), density matrices in floating point.
"""
import numpy as np
from scipy.linalg import expm

L, gamma, dt, steps = 4, 1.0, 0.3, 6
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1]).astype(complex)

def op1(o, k, n):
    m = np.array([[1]], complex)
    for j in range(n): m = np.kron(m, o if j == k else I2)
    return m

def damping_kraus_from_dilation(theta):
    """Kraus operators of one site's Stinespring step, read off the 4x4 unitary with the ancilla starting in |0>."""
    def ry(t): return np.array([[np.cos(t/2), -np.sin(t/2)], [np.sin(t/2), np.cos(t/2)]])
    P0, P1 = np.diag([1, 0]), np.diag([0, 1])
    cry = np.kron(P0, I2) + np.kron(P1, ry(theta))           # system (first) controls ancilla
    cnot = np.kron(I2, P0) + np.kron(X, P1)                  # ancilla controls, system flips
    U = cnot @ cry
    return [U.reshape(2, 2, 2, 2)[:, a, :, 0] for a in (0, 1)]  # <a|_anc U |0>_anc

def run(Jx, Jy, Jz=1.0, rho0=None):
    n = L; d = 2**n
    bonds = [(k, (k+1) % L) for k in range(L)]
    def bond_gate(k, l):
        h = 0.5*(Jx*op1(X,k,n)@op1(X,l,n) + Jy*op1(Y,k,n)@op1(Y,l,n) + Jz*op1(Z,k,n)@op1(Z,l,n))
        return expm(-1j*dt*h)
    even = [b for i, b in enumerate(bonds) if i % 2 == 0]; odd = [b for i, b in enumerate(bonds) if i % 2 == 1]
    U = np.eye(d, dtype=complex)
    for b in even + odd: U = bond_gate(*b) @ U
    theta = 2*np.arcsin(np.sqrt(1 - np.exp(-gamma*dt)))
    K = damping_kraus_from_dilation(theta)
    Ks = [[op1(k, s, n) for k in K] for s in range(L)]
    WX = np.eye(1); WY = np.eye(1)
    for _ in range(L): WX = np.kron(WX, X); WY = np.kron(WY, Y)
    rho = rho0.copy(); out = []
    for step in range(steps + 1):
        out.append((np.trace(WX@rho).real, np.trace(WY@rho).real))
        rho = U @ rho @ U.conj().T
        for s in range(L):
            rho = sum(k @ rho @ k.conj().T for k in Ks[s])
    return np.array(out)

rng = np.random.default_rng(3)
# a random pure product state with both full-weight strings nonzero, plus a random mixed state
psi = np.array([1], complex)
for _ in range(L):
    v = rng.normal(size=2) + 1j*rng.normal(size=2); psi = np.kron(psi, v/np.linalg.norm(v))
A = rng.normal(size=(2**L, 2**L)) + 1j*rng.normal(size=(2**L, 2**L)); mixed = A@A.conj().T; mixed /= np.trace(mixed)
predicted = np.exp(-L*gamma*dt/2)
worst = 0.0
for (Jx, Jy) in [(3, 2), (-1.7, 0.4), (1, 1), (4, -4)]:
    for name, r0 in (("product", np.outer(psi, psi.conj())), ("mixed", mixed)):
        o = run(Jx, Jy, rho0=r0)
        ratios = o[1:]/o[:-1]
        dev = np.max(np.abs(ratios - predicted))
        worst = max(worst, dev)
        print(f"Jx={Jx:5} Jy={Jy:5} {name:8s} per-step ratio X^L {ratios[:,0].min():.15f}..{ratios[:,0].max():.15f}"
              f"  Y^L {ratios[:,1].min():.15f}..{ratios[:,1].max():.15f}  predicted {predicted:.15f}")
print(f"largest deviation from exp(-L*gamma*dt/2): {worst:.2e}")
print(f"at L = 40 after one step (dt = 0.3, gamma = 1): exp(-L*gamma*dt/2) = {np.exp(-40*0.15):.4f}; "
      f"after ten steps {np.exp(-40*1.5):.1e}")
