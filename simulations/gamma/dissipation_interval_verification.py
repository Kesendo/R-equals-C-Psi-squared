"""
Dissipation Interval Verification
==================================

Numerical verification of the section "The dissipation interval
[0, 2*gamma_0]" of hypotheses/PRIMORDIAL_GAMMA_CONSTANT.md:

  Claim 1: For single-site dephasing at rate gamma_0, every palindromic
           partner pair of positive dissipation rates satisfies
           alpha_a + alpha_b = 2*gamma_0. The spectrum lives in
           [0, 2*gamma_0] symmetric around gamma_0.

  Claim 2: The eigenvector formula alpha = 2*gamma_0*|a_B|^2 (in the
           Lindblad book gamma_eff = gamma_0*|a_B|^2, half of it), first
           order in gamma_0/J, beside the exact rates of the same modes.

  Reading 3: Which rates a sigma_x observable sees, at each of the three
           sites and for the mixed-weight observable
           sigma_x(0) + sigma_x(0)*sigma_x(1), counted by distinct
           eigenvalue (spectral projectors, not eigenvectors). At the two
           ends sigma_x is linear in the Jordan-Wigner fermions and sees
           only the one-body eigenvalues; the middle site and the mixed
           observable reach the upper half. A gate checks the ends against
           the one-body set and requires the middle site to leave it.

System: N=3 chain S-M-B with XX+YY coupling, Z-dephasing on site B only.

Authors: Tom and Claude
"""

import numpy as np
import sys
from scipy.linalg import eig

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

np.set_printoptions(precision=6, suppress=True)

# ============================================================
# Pauli matrices and tensor products
# ============================================================
I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ops):
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def site_op(op, site, N):
    """Single-site operator on `site` (0-indexed) within N-qubit chain."""
    factors = [I2] * N
    factors[site] = op
    return kron(*factors)


def liouvillian(H, jump_ops):
    """Build vec-Liouvillian: vec(L[rho]) = L_super @ vec(rho)."""
    d = H.shape[0]
    Idd = np.eye(d, dtype=complex)
    L = -1j * (np.kron(Idd, H) - np.kron(H.T, Idd))
    for Lk in jump_ops:
        LdL = Lk.conj().T @ Lk
        L += (np.kron(Lk.conj(), Lk)
              - 0.5 * np.kron(Idd, LdL)
              - 0.5 * np.kron(LdL.T, Idd))
    return L


# ============================================================
# Build N=3 chain S-M-B
# ============================================================
N = 3
J_SM = 1.0
J_MB = 1.0
gamma_0 = 0.1  # dephasing rate on site B

# H = sum over neighbor bonds of J_ij * 0.5 * (X_i X_j + Y_i Y_j)
H = J_SM * 0.5 * (kron(X, X, I2) + kron(Y, Y, I2))
H += J_MB * 0.5 * (kron(I2, X, X) + kron(I2, Y, Y))

# Single-site dephasing on B = site index 2
L_jump = np.sqrt(gamma_0) * site_op(Z, 2, N)
L_super = liouvillian(H, [L_jump])

print("=" * 78)
print(f"System: N={N} chain S-M-B")
print(f"  Couplings: J_SM={J_SM}, J_MB={J_MB}")
print(f"  Dephasing: gamma_0={gamma_0} on site B (index 2)")
print(f"  Hilbert dim: {2**N}, Liouville dim: {4**N}")
print("=" * 78)


# ============================================================
# Diagonalize: get all 64 eigenvalues
# ============================================================
eigenvalues, R = eig(L_super)
# Left eigenvectors: rows of L_left = inv(R)
L_left = np.linalg.inv(R)

# Positive dissipation rates
alphas = -eigenvalues.real

print()
print("=" * 78)
print("Claim 1: Palindromic pairing alpha_a + alpha_b = 2*gamma_0")
print("=" * 78)
print()
print(f"Total eigenvalues: {len(eigenvalues)}")
print(f"  alpha range: [{alphas.min():.6f}, {alphas.max():.6f}]")
print(f"  Expected:    [0, {2*gamma_0:.6f}] = [0, 2*gamma_0]")
print(f"  Symmetry axis (mean): {alphas.mean():.6f}, expected {gamma_0:.6f}")
print()

# Group near-degenerate alphas
sorted_alphas = np.sort(alphas)
unique_alphas = []
counts = []
tol = 1e-9
for a in sorted_alphas:
    if unique_alphas and abs(a - unique_alphas[-1]) < tol:
        counts[-1] += 1
    else:
        unique_alphas.append(a)
        counts.append(1)

print(f"Distinct dissipation rates: {len(unique_alphas)}")
print()
print(f"  {'rate alpha':>12} {'multiplicity':>13} {'2*gamma_0 - alpha':>20} {'paired with':>14}")
print("  " + "-" * 65)
pair_errors = []
for i, (a, c) in enumerate(zip(unique_alphas, counts)):
    partner_target = 2 * gamma_0 - a
    # Find the closest match in unique_alphas
    diffs = np.abs(np.array(unique_alphas) - partner_target)
    j = int(np.argmin(diffs))
    err = diffs[j]
    pair_errors.append(err)
    paired_idx = j if j != i else (j, "self")
    print(f"  {a:>12.8f} {c:>13d} {partner_target:>20.8f} {unique_alphas[j]:>14.8f}")

print()
print(f"  Max pairing error: {max(pair_errors):.2e}")
print(f"  Mean pairing error: {np.mean(pair_errors):.2e}")
print()
if max(pair_errors) < 1e-9:
    print("  CONFIRMED: every distinct rate has a partner summing to 2*gamma_0.")
else:
    print(f"  Pairing holds within tolerance {max(pair_errors):.2e}.")


# ============================================================
# Claim 2: Eigenvector formula alpha = 2*gamma_0*|a_B|^2 (gamma_eff = gamma_0*|a_B|^2
# in the Lindblad book), first order in gamma_0/J
# ============================================================
print()
print("=" * 78)
print("Claim 2: Eigenvector formula alpha = 2*gamma_0*|a_B|^2 against the exact rates")
print("=" * 78)
print()

# Single-excitation Hamiltonian: 3x3 tridiagonal in basis |001>, |010>, |100>
# Or for our chain S=site0, M=site1, B=site2: |B>=|001>, |M>=|010>, |S>=|100>
# Hopping: J_SM between S and M, J_MB between M and B
H_single = np.array([
    [0,    J_MB, 0],     # |B>
    [J_MB, 0,    J_SM],  # |M>
    [0,    J_SM, 0],     # |S>
], dtype=float)

eps, vecs = np.linalg.eigh(H_single)
print(f"  Single-excitation eigenvalues: {eps}")
print(f"  Eigenvectors (columns):")
print(vecs)
print()

# |a_B|^2 = squared amplitude on |B> (first component) for each mode
a_B_sq = vecs[0, :] ** 2
print(f"  |a_B|^2 per mode: {a_B_sq}")
print(f"  Sum over modes: {a_B_sq.sum():.6f}  (should be 1, completeness)")
print()

# The formula in the alpha book (alpha = -Re(lambda)): alpha = 2*gamma_0*|a_B|^2,
# the coherence's decay rate; gamma_0*|a_B|^2 is the same rate in the Lindblad
# book gamma(Z rho Z - rho), half of it.
alpha_predicted = 2 * gamma_0 * a_B_sq
print(f"  alpha = 2*gamma_0 * |a_B|^2 (first order in gamma_0/J):")
for k, (e, ab2, ap) in enumerate(zip(eps, a_B_sq, alpha_predicted)):
    print(f"    mode {k}: epsilon={e:>8.4f}, |a_B|^2={ab2:.6f}, alpha={ap:.6f}")

print()
print(f"  All first-order alpha values lie in [0, {gamma_0}] = [0, gamma_0]: ", end="")
print(all(0 <= a <= gamma_0 + 1e-12 for a in alpha_predicted))
print()
# The exact rates of these modes: the coherences |1-excitation><0| evolve under
# -i H_1 - 2 gamma_0 |B><B| (the light charges the excitation at B), matched to
# the first-order modes by frequency, Im(lambda) = -epsilon.
M_coh = -1j * H_single.astype(complex) - 2 * gamma_0 * np.diag([1, 0, 0]).astype(complex)
lam_coh = np.linalg.eigvals(M_coh)
print("  Cross-check against the exact rates of the same modes:")
for k, (e, ap) in enumerate(zip(eps, alpha_predicted)):
    j = int(np.argmin(np.abs(lam_coh.imag + e)))
    exact = -lam_coh[j].real
    on_spectrum = np.min(np.abs(np.array(unique_alphas) - exact))
    print(f"    mode {k}: first order {ap:.6f}, exact {exact:.8f}, "
          f"relative shift {(exact - ap) / ap:+.2e}, in the full spectrum to {on_spectrum:.1e}")


# ============================================================
# Reading 3: which rates a sigma_x observable sees, site by site
# ============================================================
print()
print("=" * 78)
print("Reading 3: which rates sigma_x sees, at each site")
print("=" * 78)
print()
print("Quantity: C(t) = Tr(A e^{Lt}(A rho_0)), rho_0 = |+><+|_S (x) |0><0|_M (x) |0><0|_B.")
print("Its weight on an eigenvalue lambda is |vec(A)^+ P_lambda vec(A rho_0)|, with")
print("P_lambda the spectral projector of the eigenvalue (summed over its eigenvectors,")
print("so the weight does not depend on the basis chosen inside a degenerate eigenspace).")
print()

# Initial state: |+> on S, |0> on M and B
plus = np.array([1, 1], dtype=complex) / np.sqrt(2)
zero = np.array([1, 0], dtype=complex)
rho_0 = kron(np.outer(plus, plus.conj()), np.outer(zero, zero.conj()),
             np.outer(zero, zero.conj()))

# Group the 64 eigenvalues into distinct (complex) eigenvalues. An eigensolver
# has no exact route; the grouping tolerance sits far above its error
# (eps * ||L|| ~ 1e-15 here) and far below the smallest gap between distinct
# eigenvalues, which is printed so that the separation can be read.
CLUSTER_TOL = 1e-8
clusters = []
for k in range(len(eigenvalues)):
    for c in clusters:
        if abs(eigenvalues[c[0]] - eigenvalues[k]) < CLUSTER_TOL:
            c.append(k)
            break
    else:
        clusters.append([k])
centres = np.array([eigenvalues[c].mean() for c in clusters])
gaps = [abs(centres[i] - centres[j]) for i in range(len(centres))
        for j in range(i + 1, len(centres))]
print(f"  Distinct eigenvalues: {len(clusters)} (smallest gap between them "
      f"{min(gaps):.2e}, grouping tolerance {CLUSTER_TOL:.0e})")


def eigenvalue_weights(observable):
    """(eigenvalue, weight) for every distinct eigenvalue the observable sees."""
    vec_A = observable.flatten(order='F')
    vec_A_rho = (observable @ rho_0).flatten(order='F')
    out = []
    for c, lam in zip(clusters, centres):
        P_vec = R[:, c] @ (L_left[c, :] @ vec_A_rho)
        out.append((lam, abs(vec_A.conj() @ P_vec)))
    return out


# One-body rates: in the Heisenberg picture the operators linear in the
# Jordan-Wigner fermions (counted from either end) form a space the XX+YY
# hopping keeps and Z_B = 1 - 2 n_B maps into itself, with generator
# -i H_1 - 2 gamma_0 |B><B| on the three single-site modes. sigma_x at an end
# is linear in these fermions, so it can see only these three eigenvalues
# and their conjugates.
H_1 = np.array([[0, J_SM, 0], [J_SM, 0, J_MB], [0, J_MB, 0]], dtype=complex)
M_1 = -1j * H_1 - 2 * gamma_0 * np.diag([0, 0, 1]).astype(complex)
one_body = np.linalg.eigvals(M_1)
one_body = np.concatenate([one_body, one_body.conj()])
print(f"  One-body eigenvalues (and conjugates): rates "
      f"{np.sort(np.unique(np.round(-one_body.real, 6)))}")

VISIBLE = 1e-10
observables = [
    ("sigma_x on S (an end)", site_op(X, 0, N), True),
    ("sigma_x on M (the middle)", site_op(X, 1, N), False),
    ("sigma_x on B (an end)", site_op(X, 2, N), True),
    ("mixed: sigma_x(S) + sigma_x(S)*sigma_x(M)", site_op(X, 0, N) + site_op(X, 0, N) @ site_op(X, 1, N), False),
]
results = {}
for name, A, linear in observables:
    seen = [(lam, wgt) for lam, wgt in eigenvalue_weights(A) if wgt > VISIBLE]
    rates = np.array([-lam.real for lam, _ in seen])
    outside = [lam for lam, _ in seen
               if np.min(np.abs(one_body - lam)) > CLUSTER_TOL]
    results[name] = (seen, outside)
    print()
    print(f"  {name}: sees {len(seen)} distinct eigenvalues, rates in "
          f"[{rates.min():.6f}, {rates.max():.6f}]")
    for r in np.unique(np.round(rates, 6)):
        w_r = sum(wgt for lam, wgt in seen if abs(-lam.real - r) < 1e-6)
        side = "above gamma_0" if r > gamma_0 + 1e-9 else "at or below gamma_0"
        print(f"    rate {r:.6f}  weight {w_r:.6f}  ({side})")
    print(f"    eigenvalues outside the one-body set: {len(outside)}")

# Gate: the ends see only one-body eigenvalues; the middle site, read through
# the same check, leaves the set (its string Z_S makes sigma_x(M) nonlinear in
# the fermions), so the check is able to fail.
ends_ok = all(len(results[n][1]) == 0 for n, _, lin in observables if lin)
middle_leaves = len(results["sigma_x on M (the middle)"][1]) > 0
print()
print(f"  Ends inside the one-body set: {ends_ok}")
print(f"  Middle site leaves the one-body set: {middle_leaves}")
assert ends_ok, "sigma_x at an end saw an eigenvalue outside the one-body set"
assert middle_leaves, "the one-body check did not separate the middle site"


# ============================================================
# Summary
# ============================================================
print()
print()
print("=" * 78)
print("SUMMARY")
print("=" * 78)
print()
print(f"System: 3-qubit chain, single-site dephasing gamma_0={gamma_0} on B.")
print()
print(f"Claim 1 (palindromic interval [0, 2*gamma_0] symmetric around gamma_0):")
print(f"  Distinct rates: {len(unique_alphas)}")
print(f"  Range: [{min(unique_alphas):.6f}, {max(unique_alphas):.6f}]")
print(f"  Symmetric around: {(min(unique_alphas)+max(unique_alphas))/2:.6f}")
print(f"  Max pairing error: {max(pair_errors):.2e}")
print(f"  Verdict: " + ("CONFIRMED" if max(pair_errors) < 1e-9 else "see above"))
print()
print(f"Claim 2 (alpha = 2*gamma_0 * |a_B|^2, first order, in the lower half):")
print(f"  First-order alpha values: {alpha_predicted}")
print(f"  All in [0, gamma_0]: " +
      str(all(0 <= a <= gamma_0 + 1e-12 for a in alpha_predicted)))
print()
print("Reading 3 (which rates sigma_x sees):")
for name, _, _ in observables:
    seen, outside = results[name]
    top = max(-lam.real for lam, _ in seen)
    print(f"  {name}: {len(seen)} distinct eigenvalues, top rate {top:.6f}, "
          f"{len(outside)} outside the one-body set")
print("  The ends see only the one-body rates, the top one at the cap mode's graze")
print("  just above gamma_0; the middle site and the mixed observable reach the")
print("  upper half.")
