"""Where the middle site of three gets its Pauli weight 3/4 from (the postscript of experiments/mirror/PRIMORDIAL_QUBIT_ALGEBRA.md).

Open chain, H = (J/2) sum_l (X_l X_{l+1} + Y_l Y_{l+1}), light on one site: the jump sqrt(gamma) Z there.  Read is the share of each
letter at each site over a whole level of the Liouvillian, all modes with one decay rate, by an orthonormal basis of the space they
span.  Inside a level the single eigenvectors are the solver's choice.

  1  Z on every site, multiplied on from the left, commutes with L and exchanges I with Z and X with Y at every site.  So in every
     level P(I) = P(Z), P(X) = P(Y), and the Pauli weight w_l = P(not I) is (1 + p_l)/2 with p_l = P(X) + P(Y).
  2  Light on an end, weak against J: in the slowest level p_l goes to |psi_1(l)|^2, the density of the chain's longest wave, and the
     distance falls like (gamma/J)^2.
  3  Light on the other end exchanges the two ends of the chain.
Exit code 1 on any failure.
"""
import itertools
import sys

import numpy as np

LETTERS = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1.0, -1.0])]      # I, X, Y, Z
FAILS = []


def check(label, ok):
    print(("  ok    " if ok else "  FAIL  ") + label, flush=True)
    if not ok:
        FAILS.append(label)


def product(*factors):
    out = np.eye(1)
    for f in factors:
        out = np.kron(out, f)
    return out


def at(N, places):
    return product(*[LETTERS[places.get(l, 0)] for l in range(N)])


def liouvillian(N, lit, gamma, J=1.0):
    """acts on rho stacked row by row"""
    one = np.eye(2 ** N)
    H = J / 2 * sum(at(N, {l: a, l + 1: a}) for l in range(N - 1) for a in (1, 2))
    Z = at(N, {lit: 3})
    return -1j * (np.kron(H, one) - np.kron(one, H.T)) + gamma * (np.kron(Z, Z.T) - np.eye(4 ** N))


def slowest_level(N, lit, gamma):
    """rate, number of modes, and the shares of I, X, Y, Z at every site in the slowest level that decays"""
    strings = list(itertools.product(range(4), repeat=N))
    to_strings = np.array([product(*[LETTERS[k] for k in s]).conj().reshape(-1) for s in strings]) / np.sqrt(2 ** N)
    values, vectors = np.linalg.eig(to_strings @ liouvillian(N, lit, gamma) @ to_strings.conj().T)
    rate = -values.real
    slowest = rate[rate > 1e-6 * gamma].min()
    basis, _ = np.linalg.qr(vectors[:, np.abs(rate - slowest) < 1e-6 * gamma])
    weight = (np.abs(basis) ** 2).sum(1) / basis.shape[1]
    return slowest, basis.shape[1], np.array([[sum(w for w, s in zip(weight, strings) if s[l] == a) for a in range(4)] for l in range(N)])


def flipped_weight(shares):
    return shares[:, 1] + shares[:, 2]


print("1. Z on every site")
I, X, Y, Z = LETTERS
check("one site: Z I = Z, Z Z = I, Z X = iY, Z Y = -iX",
      all(np.array_equal(a, b) for a, b in ((Z @ I, Z), (Z @ Z, I), (Z @ X, 1j * Y), (Z @ Y, -1j * X))))
for N in (3, 4):
    left = np.kron(at(N, {l: 3 for l in range(N)}), np.eye(2 ** N))
    check(f"N = {N}: it commutes with L, light on any one site, entry by entry",
          all(np.array_equal(left @ L, L @ left) and np.abs(L).sum() > 0 for L in (liouvillian(N, lit, 0.25) for lit in range(N))))

print("\n2. Light on the last site")
print("   gamma/J, rate and number of modes of the slowest level, w at every site")
for N in (3, 4, 5):
    wave = np.array([2 / (N + 1) * np.sin(np.pi * (l + 1) / (N + 1)) ** 2 for l in range(N)])
    ratios = []
    for gamma in (0.1, 0.05, 0.02):
        rate, modes, shares = slowest_level(N, N - 1, gamma)
        ratios.append(np.abs(flipped_weight(shares) - wave).max() / gamma ** 2)
        print(f"   N = {N}  {gamma:<5} {rate:.6f} {modes:3d}  " + "  ".join(f"{1 - s[0]:.4f}" for s in shares))
        if gamma == 0.02:
            check(f"N = {N}: 4N modes, at the rate 2 gamma |psi_1(end)|^2 up to (gamma/J)^2",
                  modes == 4 * N and abs(rate / (2 * gamma * wave[-1]) - 1) < 10 * gamma ** 2)
    print(f"   N = {N}  (1 + |psi_1|^2)/2     " + "  ".join(f"{(1 + p) / 2:.4f}" for p in wave))
    check(f"N = {N}: the distance to it falls like (gamma/J)^2, distance / (gamma/J)^2 = " + ", ".join(f"{r:.3f}" for r in ratios),
          ratios[0] > 0.05 and max(ratios) < 1.1 * min(ratios))
print("   stronger light on three sites:")
for gamma in (0.5, 1.0):
    print(f"   N = 3  {gamma:<5} " + "  ".join(f"{1 - s[0]:.4f}" for s in slowest_level(3, 2, gamma)[2]))

print("\n3. Light on the first site")
one, other = slowest_level(3, 2, 0.1)[2], slowest_level(3, 0, 0.1)[2]
check("N = 3: the shares of the three sites in turned order; control: not in the same order",
      np.abs(one - other[::-1]).max() < 1e-9 and np.abs(one - other).max() > 1e-3)

print()
print("ALL CHECKS PASS" if not FAILS else f"{len(FAILS)} FAILED: " + "; ".join(FAILS))
sys.exit(1 if FAILS else 0)
