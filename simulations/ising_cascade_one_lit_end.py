"""Gate for experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md

H = sum_k J_k Z_k Z_{k+1} + sum_k h_k X_k + a Z_{N-1}, one jump Y_0 at rate gamma.
Strings: S_k = X_0..X_{k-1} Z_k (k < N), S_N = X_0..X_{N-1}, T_k = X_0..X_{k-1} Y_k.

Stages (each can be run alone: python simulations/ising_cascade_one_lit_end.py A):
  A  the element W, exact in integers: string arithmetic N = 2..12, dense integer matrices N = 2..6;
     the cascade cut at a site without X field; the 44 census rows of this chain at N = 3, 4
  B  both ends counted (nullities mod p: a nullity of 0 mod p is a nullity of 0, the others are upper bounds)
  C  the second-order coefficient by three routes: the chain integral, a linear solve in operator
     space, and the eigenvalue itself; its sign as a square
  D  long chains by the integral, up to N = 14, small h/J up to N = 18; other rates; the last inner site without end field
  E  the sign of epsilon: the spectrum at +-epsilon, the third order against the degree rule
  F  the pairing distance of the whole spectrum at N = 5 (a reading)
  G  larger epsilon, N = 5..8, by Arnoldi from W (a reading)
  H  the frequency count at s = N-2 (up to N = 40) and N-3 (up to N = 18): thresholds h/J = 1/3 and 1/5,
     by a solve in which nothing cancels and by the sum over modes; the amplitude over time.
     Its table stands in experiments/mirror/THE_THRESHOLD_ON_THE_CASCADE.md
  I  the whole spectrum of L as the sums over an even number of chain modes, N = 2..4, light along Y and along Z
PASS lines are checks, indented lines are readings. Without an argument all stages run, four at a time,
and the output goes to simulations/results/ising_cascade_one_lit_end.txt (two to three minutes)
"""
import itertools
import json
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.linalg import expm, null_space
from scipy.optimize import linear_sum_assignment
from scipy.sparse.csgraph import maximum_bipartite_matching

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

G = 0.5                                        # the rate in every float stage
UNEVEN_J = [1.0, 1.07, 0.94, 1.03, 0.98, 1.05]
UNEVEN_H = [1.0, 0.93, 1.08, 0.97, 1.04, 0.95, 1.02]


def check(text, ok):
    print(("PASS  " if ok else "FAIL  ") + text, flush=True)
    if not ok:
        raise SystemExit(1)


# ---- Pauli strings in integers: a string is (x, z) bit masks, the operator i^(x.z) X^x Z^z ----
def mul(p, q):
    """product of two strings: (string, power of i)"""
    (x1, z1), (x2, z2) = p, q
    x, z = x1 ^ x2, z1 ^ z2
    e = bin(x1 & z1).count("1") + bin(x2 & z2).count("1") + 2 * bin(z1 & x2).count("1") - bin(x & z).count("1")
    return (x, z), e % 4


def anti(p, q):
    return (bin(p[0] & q[1]).count("1") + bin(p[1] & q[0]).count("1")) % 2 == 1


def comm_over_2i(A, B):
    """[A, B] / 2i for real combinations of strings, exact integers"""
    out = {}
    for p, cp in A.items():
        for q, cq in B.items():
            if anti(p, q):
                r, e = mul(p, q)               # pq = i^e r with e odd
                out[r] = out.get(r, 0) + cp * cq * (1 if e == 1 else -1)
    return {k: v for k, v in out.items() if v}


def Xs(k): return (1 << k, 0)
def Zs(k): return (0, 1 << k)
def Ys(k): return (1 << k, 1 << k)
def ZZ(k): return (0, 3 << k)
def Sstr(k, N): return ((1 << k) - 1, 1 << k) if k < N else ((1 << N) - 1, 0)


def ham(J, h, a, extra=()):
    N, H = len(h), {}
    terms = [(ZZ(k), J[k]) for k in range(N - 1)] + [(Xs(k), h[k]) for k in range(N)] + [(Zs(N - 1), a)] + list(extra)
    for s, c in terms:
        H[s] = H.get(s, 0) + c
    return {s: c for s, c in H.items() if c}


def coeffs(J, h, a):
    b, N, c = list(J) + [a], len(h), []
    for k in range(N + 1):
        v = 1
        for x in h[:k]: v = v * x
        for x in b[k:]: v = v * x
        c.append(v)
    return c


def element(J, h, a):
    N = len(h)
    return {Sstr(k, N): c for k, c in enumerate(coeffs(J, h, a)) if c}


PAULI = {(0, 0): np.eye(2, dtype=int), (1, 0): np.array([[0, 1], [1, 0]]), (0, 1): np.diag([1, -1]),
         (1, 1): np.array([[0, -1j], [1j, 0]])}


def dense(op, N):
    M = np.zeros((2 ** N, 2 ** N), complex)
    for (x, z), c in op.items():
        m = np.array([[1]])
        for k in range(N):
            m = np.kron(m, PAULI[(x >> k & 1, z >> k & 1)])
        M += c * m
    return M


def stage_A():
    rng = np.random.default_rng(20261222)
    pick = lambda n: [int(v) for v in rng.integers(1, 10, n) * rng.choice([-1, 1], n)]
    worst = 0
    for N in range(2, 13):
        for _ in range(10):
            J, h, a = pick(N - 1), pick(N), pick(1)[0]
            H, W, c = ham(J, h, a), element(J, h, a), coeffs(J, h, a)
            assert len(W) == N + 1
            assert all(anti(p, q) for i, p in enumerate(W) for q in list(W)[:i])      # W^2 = sum c^2
            assert all(anti(p, Ys(0)) for p in W)
            worst = max([worst] + [abs(v) for v in comm_over_2i(H, W).values()])
            for k in range(N + 1):                                                    # control: one sign turned
                bad = dict(W); bad[Sstr(k, N)] *= -1
                assert comm_over_2i(H, bad)
            for s in range(N - 1):                                                    # control: a Z field inside
                assert comm_over_2i(ham(J, h, a, [(Zs(s), 1)]), W)
    check(f"A1 strings, N = 2..12, 10 integer chains each: [H, W] = {worst}, all strings of W anticommute "
          "pairwise and with Y_0; turning any one sign, or one inner Z field, makes [H, W] nonzero every time", worst == 0)
    res = 0
    for N in range(2, 7):
        for _ in range(5):
            J, h, a = [v % 4 + 1 for v in pick(N - 1)], [v % 4 + 1 for v in pick(N)], 3
            H, W, A = dense(ham(J, h, a), N), dense(element(J, h, a), N), dense({Ys(0): 1}, N)
            sq = sum(v * v for v in coeffs(J, h, a))
            res = max(res, abs(H @ W - W @ H).max(), abs(A @ W + W @ A).max(), abs(W @ W - sq * np.eye(2 ** N)).max())
    check(f"A2 dense integer matrices, N = 2..6: [H, W], {{Y_0, W}} and W^2 - sum c^2 all {res:g}", res == 0)
    # behind a site q without X field: any operator built from Z_q and the sites after it
    res = 0
    for _ in range(200):
        N = int(rng.integers(3, 8)); q = int(rng.integers(0, N - 1))
        J, h = pick(q), pick(q)
        H = {ZZ(k): J[k] for k in range(q)}
        H.update({Xs(k): h[k] for k in range(q)})
        for _ in range(6):
            x = int(rng.integers(0, 2 ** (N - q - 1))) << (q + 1); z = int(rng.integers(0, 2 ** (N - q))) << q
            if (x, z) != (0, 0): H[(x, z)] = H.get((x, z), 0) + pick(1)[0]
        W = {}
        for k in range(q + 1):
            v = 1
            for t in h[:k] + J[k:]: v *= t
            W[Sstr(k, N)] = v
        assert all(anti(p, Ys(0)) for p in W)
        res = max([res] + [abs(v) for v in comm_over_2i(H, W).values()])
    check(f"A3 the cut cascade up to a site q without X field, six random strings on Z_q and the sites behind, "
          f"200 random rows: [H, W] = {res}", res == 0)
    # the census of the colouring page: paths of three and four, bond ZZ, jump Y on site 0; magnitudes .30 .22 .41 .17
    def rows(o):
        if isinstance(o, list) and len(o) > 1000: return o
        return next((x for v in o.values() if (x := rows(v))), None) if isinstance(o, dict) else None
    table = rows(json.loads((Path(__file__).resolve().parent / "results" / "anticommuting_sum_certificates.json").read_text(encoding="utf-8")))
    mag = [Fraction(v, 100) for v in (30, 22, 41, 17)]; fam, same = [0, 0], 0
    for e in table:
        n = {"P3": 3, "P4": 4}.get(e["graph"])
        if not n or e["bonds"] != "Z" or e["dephasing"] != ["Y"] + [""] * (n - 1): continue
        fam[n - 3] += 1; f = e["fields"]; q = next(k for k in range(n) if f[k] not in "XY"); want = {}
        for k in range(q + 1):                    # S_k with the field letters, times Z_q
            s = f[:k] + "Z" + "I" * (n - 1 - k); s = s[:q] + ("I" if s[q] == "Z" else "Z") + s[q + 1:]
            want[s] = Fraction(1)
            for v in mag[:k]: want[s] *= v
        got = {s: Fraction(v) for s, v in e["element"].items()}
        same += set(got) == set(want) and len({got[s] / want[s] for s in want}) == 1
    check(f"A4 census rows of this chain and this light at N = 3, 4: {fam}; the cut cascade times Z_q, exactly up to one factor: {same}",
          fam == [7, 37] and same == 44)


P31 = 2147483629                               # prime below 2^31


def nullity_mod(rows, ncol):
    """nullity mod P31 of a sparse integer matrix given as a list of {col: value} rows"""
    piv = {}
    for r in rows:
        r = {c: v % P31 for c, v in r.items() if v % P31}
        while r:
            c = min(r)
            if c not in piv:
                inv = pow(r[c], P31 - 2, P31)
                piv[c] = {k: v * inv % P31 for k, v in r.items()}
                break
            f = r[c]
            for k, v in piv[c].items():
                w = (r.get(k, 0) - f * v) % P31
                if w: r[k] = w
                else: r.pop(k, None)
    return ncol - len(piv)


def ends(H, jumps, N):
    """dimensions mod p of {commutes with H and every jump} and {commutes with H, anticommutes with every jump}"""
    out = []
    for lit in (False, True):
        span = [(x, z) for x in range(2 ** N) for z in range(2 ** N) if all(anti((x, z), A) == lit for A in jumps)]
        rows = []
        for s in span:                          # the rank of the transpose is the rank
            rows.append({r[0] * 2 ** N + r[1]: v for r, v in comm_over_2i(H, {s: 1}).items()})
        out.append(nullity_mod(rows, len(span)))
    return tuple(out)


def stage_B():
    J, h, a = [7, 5, 8, 6], [3, 2, 4, 5, 3], 2
    for N in (3, 4, 5):
        j, x = J[:N - 1], h[:N]
        check(f"B1 N={N} no inner field: (near, far) = {ends(ham(j, x, a), [Ys(0)], N)}", ends(ham(j, x, a), [Ys(0)], N) == (1, 1))
        got = [ends(ham(j, x, a, [(Zs(s), 1)]), [Ys(0)], N) for s in range(N - 1)]
        check(f"B2 N={N} field 1 on site s = 0..{N-2}: {got}, so each of these rows is broken, exactly", all(g == (1, 0) for g in got))
        got = ends(ham(j, x, a, [(Zs(N - 1), 1)]), [Ys(0)], N)
        check(f"B3 N={N} the same field on the last site: {got}", got == (1, 1))
        got = [ends(ham(j, x, e), [Zs(0)], N) for e in (0, a)]
        check(f"B4 N={N} light along Z on site 0, end field 0 and {a}: {got}", got == [(1, 1), (1, 0)])
        got = [ends(ham(j, x, e), [Ys(k) for k in range(N)], N) for e in (0, a)]
        check(f"B5 N={N} light along Y on every site, end field 0 and {a}: {got}", got == [(1, 1), (1, 0)])
    rows = bad = 0                              # every nonempty set of inner fields, both signs, small and as strong as the bond
    for N, a, size in itertools.product((3, 4), (0, 2), (1, 0)):
        for n in range(1, N):
            for sites in itertools.combinations(range(N - 1), n):
                for sg in itertools.product((1, -1), repeat=n):
                    extra = [(Zs(s), e * (size or J[s])) for s, e in zip(sites, sg)]
                    rows += 1; bad += ends(ham(J[:N - 1], h[:N], a, extra), [Ys(0)], N) != (1, 0)
    check(f"B6 fields on every choice of inner sites at N = 3, 4, both signs, size 1 or the bond's own, with and without end field: {rows} rows, not (near, far) = (1, 0): {bad}", bad == 0)
    worst = 0                                   # every pattern of vanishing couplings: the cascade cut at the first h_q = 0
    for m in range(64):
        J3, h3, a3 = [J[k] * (m >> k & 1) for k in range(2)], [h[k] * (m >> (2 + k) & 1) for k in range(3)], a * (m >> 5 & 1)
        q = next((k for k in range(3) if h3[k] == 0), 3); W = {}
        for k in range(q + 1):
            v = 1
            for x in h3[:k] + (J3 + [a3])[k:q]: v *= x
            if v: W[Sstr(k, 3)] = v
        worst = max([worst] + [abs(v) for v in comm_over_2i(ham(J3, h3, a3), W).values()])
    check(f"B7 N=3, all 64 patterns of zero and nonzero couplings: the cascade cut at the first site without X field "
          f"has [H, W] = {worst}", worst == 0)


# ---- the hopping chain S_0, T_0, S_1, T_1, ..., S_N ----
def chain(J, h, a, lit=1):
    N, b = len(h), list(J) + [a]
    m = np.zeros((2 * N + 1, 2 * N + 1))
    for k in range(N):                          # column = image: S_k -> -2 h_k T_k + 2 b_{k-1} T_{k-1}, T_k -> 2 h_k S_k - 2 b_k S_{k+1}
        m[2 * k + 1, 2 * k] -= 2 * h[k]; m[2 * k, 2 * k + 1] += 2 * h[k]
        m[2 * k + 2, 2 * k + 1] -= 2 * b[k]; m[2 * k + 1, 2 * k + 2] += 2 * b[k]
    m[lit, lit] = -2 * G                        # place 1 is T_0 = Y_0, place 0 is S_0 = Z_0
    return m


def weight(J, h, a, s):
    c = np.array(coeffs(J, h, a), float)
    return (c[s + 1:] ** 2).sum() / (c ** 2).sum()


def integral(J, h, a, s, tol=1e-9, keep_tail=False):
    """4 w_s * int_0^inf det[U^T e^{mt} U] dt, cut where the slowest exponent has fallen to tol; (value, w_s, rest)"""
    m, N = chain(J, h, a), len(h)
    zero = np.zeros(2 * N + 1); zero[0::2] = coeffs(J, h, a)
    assert np.abs(m @ zero).max() <= 1e-13 * np.abs(zero).max() * np.abs(m).max()
    B = np.eye(2 * N + 1)[:, 2 * s + 1:]                         # T_s, S_{s+1}, ..., S_N
    t = zero[2 * s + 1:] / np.linalg.norm(zero[2 * s + 1:])
    U = B if keep_tail else B @ np.linalg.svd(t[None, :])[2][1:].T
    ev, R = np.linalg.eig(m); left, right = U.T @ R, np.linalg.inv(R) @ U
    kap = -np.sort(-ev.real)[:left.shape[0]].sum()               # slowest possible exponent of the determinant
    fmax = np.abs(ev.imag).sum() / 2 + 1
    T, dt = min(np.log(1 / tol) / abs(kap), 4e5 / fmax), 2 * np.pi / fmax / 12
    n, tot = int(T / dt) + 1, 0
    x, wt = np.polynomial.legendre.leggauss(4)
    for i0 in range(0, n, 20000):
        i = np.arange(i0, min(n, i0 + 20000)); tt = ((i[:, None] + .5 + x[None, :] / 2) * dt).ravel()
        E = np.einsum("ia,ta,aj->tij", left, np.exp(tt[:, None] * ev[None, :]), right, optimize=True)
        tot += (np.linalg.det(E) * np.tile(wt / 2 * dt, len(i))).sum()
    w = weight(J, h, a, s)
    return 4 * w * tot.real, w, abs(np.exp(kap * n * dt))


# ---- operator space, vectorized row by row ----
SP = {(0, 0): sp.identity(2, dtype=complex, format="csr"), (1, 0): sp.csr_matrix([[0, 1], [1, 0]], dtype=complex),
      (0, 1): sp.csr_matrix([[1, 0], [0, -1]], dtype=complex), (1, 1): sp.csr_matrix([[0, -1j], [1j, 0]])}


def sparse(op, N):
    M = sp.csr_matrix((2 ** N, 2 ** N), dtype=complex)
    for (x, z), c in op.items():
        m = sp.identity(1, dtype=complex, format="csr")
        for k in range(N):
            m = sp.kron(m, SP[(x >> k & 1, z >> k & 1)], format="csr")
        M = M + c * m
    return M


def shifted(H, N, jump=(1, 1)):
    """K = L + 2 gamma, by default with the jump Y_0"""
    A, I = sparse({jump: 1}, N), sp.identity(2 ** N, dtype=complex, format="csr")
    return (-1j * (sp.kron(H, I) - sp.kron(I, H.T)) + G * (sp.kron(A, A.T) + sp.kron(I, I))).tocsc()


def ad(Z, N):
    I = sp.identity(2 ** N, dtype=complex, format="csr")
    return (-1j * (sp.kron(Z, I) - sp.kron(I, Z.T))).tocsr()


def unit_W(J, h, a, N):
    W = sparse(element(J, h, a), N).toarray().ravel()
    return W / np.linalg.norm(W)


def solver(K, W):
    """x with K x = y, x orthogonal to W, for y orthogonal to W (W spans both kernels of K)"""
    n = len(W); w = sp.csc_matrix(W[:, None])
    lu = sla.splu(sp.bmat([[K, w], [w.conj().T, None]], format="csc"))
    return lambda y: lu.solve(np.append(y, 0))[:n]


def orders(J, h, a, s):
    """second and third order coefficients of the eigenvalue of K at W, by linear solves"""
    N = len(h); W = unit_W(J, h, a, N); solve = solver(shifted(sparse(ham(J, h, a), N), N), W)
    V = ad(sparse({Zs(s): 1}, N), N); d = V @ W; x = solve(d)
    return np.vdot(d, x), -np.vdot(d, solve(V @ x))


def branch(J, h, a, s, e):
    """the eigenvalue of K(e) whose eigenvector overlaps W most"""
    N = len(h); W = unit_W(J, h, a, N); K = shifted(sparse(ham(J, h, a, [(Zs(s), e)]), N), N)
    if N <= 4: ev, X = np.linalg.eig(K.toarray())
    else: ev, X = sla.eigs(K, k=4, sigma=-1e-3, which="LM", tol=1e-14)
    i = np.argmax(np.abs(W.conj() @ X) / np.linalg.norm(X, axis=0))
    return ev[i].real


def uneven(N, h): return UNEVEN_J[:N - 1], [h * v for v in UNEVEN_H[:N]]


def stage_C():
    worst = 0; ctrl = np.inf
    for N, h, a in ((3, .3, .3), (4, .3, .3), (5, .3, .3), (5, 1.5, .3), (4, .3, 0.), (5, .6, 0.), (5, .6, 1.)):
        J, x = uneven(N, h)
        for s in range(N - 1):
            f, w, rest = integral(J, x, a, s, tol=1e-9)
            d = orders(J, x, a, s)[0]
            wrong = integral(J, x, a, s, tol=1e-9, keep_tail=True)[0]
            dev, off = abs(f / d.real - 1), abs(wrong / d.real - 1)
            if a: ctrl = min(ctrl, off)           # at a = 0 the tail is S_N, which nothing couples to: it may stay in
            print(f"      N={N} h={h} a={a} s={s}: integral {f:.6e}  solve {d.real:.6e} {d.imag:+.0e}i  w_s {w:.3e}  "
                  f"rel. deviation {dev:.0e}  rest of the cut {rest:.0e}  with the tail left in {off:.0e}", flush=True)
            if rest < 1e-8: worst = max(worst, dev)
    check(f"C1 the chain integral meets the linear solve in operator space: worst relative deviation {worst:.0e} "
          f"where the cut leaves < 1e-8; with W's tail left in U it is at least {ctrl:.2f} on every row with an end field", worst < 1e-7 and ctrl > 1e-3)
    for N, a in ((3, .3), (4, .3), (5, 1.)):
        J, x = uneven(N, .3)
        f, w, _ = integral(J, x, a, N - 1); d = orders(J, x, a, N - 1)[0]; nb = orders(J, x, a, N - 2)[0].real
        check(f"C2 N={N} a={a} field on the last site, weight {w:.1e}: integral {f:.0e}, solve {abs(d):.0e}, "
              f"against {nb:.1e} one site before", abs(f) < 1e-6 * nb and abs(d) < 1e-6 * nb)
    for N, s in ((4, 0), (4, 1), (5, 1), (5, 2)):
        J, x = uneven(N, .6); d2, d3 = (v.real for v in orders(J, x, .7, s))
        f = integral(J, x, .7, s)[0]
        r = [branch(J, x, .7, s, e) / e ** 2 - d2 - e * d3 for e in (.04, .02, .01)]
        q = [r[0] / r[1], r[1] / r[2]]
        check(f"C3 N={N} s={s}: integral {f:.6e}, solve {d2:.6e}; the eigenvalue over e^2 minus the two orders {r[0]:+.2e} {r[1]:+.2e} {r[2]:+.2e} "
              f"at e = .04 .02 .01, ratios {q[0]:.2f} {q[1]:.2f} (4 for a remainder ~ e^2)", all(3.6 < v < 4.4 for v in q) and abs(f / d2 - 1) < 1e-7)
    for a in (.7, 0.):
        row = [(orders(*uneven(N, .6), a, s)[0].real, dark_square(*uneven(N, .6), a, s), s == N - 1) for N in (3, 4, 5) for s in range(N)]
        inner, last = [(u, v) for u, v, z in row if not z], [abs(u) for u, v, z in row if z]
        check(f"C4 a={a}, N = 3, 4, 5: the coefficient against 2 gamma times the square of the undamped-letter part of K^-1 V W, worst relative "
              f"deviation {max(abs(u / v - 1) for u, v in inner):.0e}; smallest value before the last site {min(u for u, _ in inner):.1e}, "
              f"largest on the last site {max(last):.0e}", all(abs(u / v - 1) < 1e-9 for u, v in inner) and min(u for u, _ in inner) > 1e-3 and max(last) < 1e-12)


def by_modes(J, h, a, s):
    """the integral as a sum over sets of chain modes (Cauchy-Binet), for a small block and values of order one"""
    m, N = chain(J, h, a), len(h)
    zero = np.zeros(2 * N + 1); zero[0::2] = coeffs(J, h, a); t = zero[2 * s + 1:] / np.linalg.norm(zero[2 * s + 1:])
    U = np.eye(2 * N + 1)[:, 2 * s + 1:] @ np.linalg.svd(t[None, :])[2][1:].T
    ev, R = np.linalg.eig(m); left, right = U.T @ R, np.linalg.inv(R) @ U; null = np.argmin(np.abs(ev))
    I = np.array([c for c in itertools.combinations(range(2 * N + 1), U.shape[1]) if null not in c])
    dets = np.linalg.det(np.moveaxis(left[:, I], 0, 1)) * np.linalg.det(right[I])
    parts = -4 * weight(J, h, a, s) * dets / ev[I].sum(1)
    by_modes.floor = 2.0 ** -52 * np.abs(parts).sum()            # one rounding of every part: a scale, not a bound (the eigenvectors err too)
    return parts.sum().real


def by_solve(J, h, a, s):
    """the same number as a square, so that nothing cancels: with e the antisymmetrised product of the p = 2(N-s)-1 directions
    of the block and C_p the chain on p-fold products, the integral is -<e, y> for C_p y = e, and that is 2 gamma |y on T_0|^2.
    -<e, y> reads y at the block, the square reads it at the light: by_solve.apart keeps the worst relative distance of the two"""
    N, d, p = len(h), 2 * len(h) + 1, 2 * (len(h) - s) - 1; m = chain(J, h, a)
    sets = np.array(list(itertools.combinations(range(d), p))); key = lambda q: q @ d ** np.arange(p - 1, -1, -1); keys = key(sets)
    row, col = [np.arange(len(sets))], [np.arange(len(sets))]; val = [m.diagonal()[sets].sum(1)]
    for i, step in itertools.product(range(p), (1, -1)):         # one factor hops to a neighbouring free place: the order is kept
        to = sets[:, i] + step; ok = (to >= 0) & (to < d) & (np.delete(sets, i, 1) != to[:, None]).all(1)
        new = sets[ok].copy(); new[:, i] = to[ok]
        row.append(np.searchsorted(keys, key(new))); col.append(np.nonzero(ok)[0]); val.append(m[to[ok], sets[ok, i]])
    A = sp.csc_matrix((np.concatenate(val), (np.concatenate(row), np.concatenate(col))), shape=(len(sets),) * 2)
    t = np.zeros(d); t[0::2] = coeffs(J, h, a); E = np.zeros((d, p)); E[2 * s + 1:] = null_space(t[None, 2 * s + 1:])
    e = np.linalg.det(E[sets]); lit = (sets == 1).any(1)
    if p <= 3: y = sla.splu(A).solve(e)
    else:                                                        # five factors: too large to factorize, so iterate, and twice again for the rest
        y = np.zeros(len(e))
        for _ in range(3): y = y + sla.lsqr(A, e - A @ y, atol=1e-10, btol=1e-10, conlim=0, iter_lim=6000)[0]
    assert np.linalg.norm(A @ y - e) < 1e-12 * np.linalg.norm(e)
    square = 2 * G * (y[lit] ** 2).sum(); by_solve.apart = max(getattr(by_solve, "apart", 0), abs(-(e @ y) / square - 1))
    return 4 * weight(J, h, a, s) * square


def dark_square(J, h, a, s):
    """2 gamma |part of K^-1 V W that commutes with Y_0|^2 / |W|^2"""
    N = len(h); W = unit_W(J, h, a, N); K = shifted(sparse(ham(J, h, a), N), N)
    x = solver(K, W)(ad(sparse({Zs(s): 1}, N), N) @ W).reshape(2 ** N, -1); A = sparse({Ys(0): 1}, N)
    return 2 * G * np.linalg.norm((x + A @ (A.T @ x.T).T) / 2) ** 2


def stage_D():
    global G
    flat, raw = {}, {}
    for h in (.3, .6, .8, 1., 1.5):
        print(f"      h = {h}, J = a = 1, gamma = {G}: the coefficient of e^2, s = 0, 1, 2, ...", flush=True)
        for N in (6, 8, 10, 12, 14):
            r = [integral([1.] * (N - 1), [h] * N, 1., s, tol=1e-7) for s in range(N - 1)]
            assert max(v[2] for v in r) < 1e-4
            print(f"        N={N:2d} " + " ".join(f"{v[0]:.2e}" for v in r), flush=True)
        print(f"        N=14 over w_s " + " ".join(f"{v[0] / v[1]:.2e}" for v in r), flush=True)
        flat[h] = [v[0] / v[1] for v in r]; raw[h] = [v[0] for v in r]
    for h, lo, hi, page in ((.3, 4, 8, 1.03), (.6, 3, 7, 1.01)):
        v = flat[h][lo:hi + 1]
        check(f"D1 h={h}: over w_s the coefficient varies by a factor {max(v) / min(v):.3f} for s = {lo}..{hi}, "
              f"where the coefficient itself falls by {raw[h][lo] / raw[h][hi]:.1e}", max(v) / min(v) < page)
    for h, top in ((.25, 10), (.2, 10), (.15, 7)):
        r = [integral([1.] * 17, [h] * 18, 1., s, tol=1e-6) for s in range(top)]; assert max(v[2] for v in r) < 1e-4
        print(f"      h = {h}, J = a = 1, N = 18: the coefficient over w_s, s = 0..{top - 1}: " + " ".join(f"{v[0] / v[1]:.2e}" for v in r)
              + f"; from site to site the coefficient falls by " + " ".join(f"{u[0] / v[0]:.0f}" for u, v in zip(r, r[1:]))
              + f"; (J/h)^2 = {h ** -2:.0f}, (J/h)^4 = {h ** -4:.0f}", flush=True)
    print("      h = 0.6, J = a = 1, N = 12, other rates: the coefficient over w_s, s = 0..6", flush=True)
    col = []
    for G in (.1, .5, 2.):
        r = [integral([1.] * 11, [.6] * 12, 1., s, tol=1e-6) for s in range(7)]; assert max(v[2] for v in r) < 1e-4
        col.append([v[0] / v[1] for v in r]); print(f"        gamma={G} " + " ".join(f"{v:.4f}" for v in col[-1]), flush=True)
    G = .5
    vary = [max(c) / min(c) for c in zip(*col)]
    check(f"D2 from gamma = 0.1 to 2 it varies by a factor {vary[0]:.2f} at s = 0 and by at most {max(vary[3:]):.3f} at s = 3..6",
          max(vary[3:]) < 1.02 and vary[0] > 2)
    print("      h = 0.6, J = 1, a = 0: the coefficient of e^2; (cut) marks an integral stopped early", flush=True)
    for N in (4, 6, 8):
        r = [integral([1.] * (N - 1), [.6] * N, 0., s, tol=1e-5) for s in range(N - 1)]
        print(f"        N={N:2d} " + " ".join(f"{v[0]:.2e}{'' if v[2] < 1e-3 else '(cut)'}" for v in r), flush=True)
    two = [(by_modes([1.] * (N - 1), [.6] * N, 0., N - 2), integral([1.] * (N - 1), [.6] * N, 0., N - 2, tol=1e-5)[0]) for N in (4, 6)]
    check("D3 the sum over sets of modes against the integral at a = 0, s = N-2, N = 4, 6: " + ", ".join(f"{u:.5f} {v:.5f}" for u, v in two),
          all(abs(u / v - 1) < 1e-3 for u, v in two))
    for h in (.2, .3):
        J, x = [1.] * 8, [h] * 9; slow = np.sort(np.abs(np.linalg.eigvals(chain(J, x, 0.) + 2 * G * np.diag(np.arange(19) == 1)).imag))[:4]
        print(f"        h = {h}, a = 0, s = N-2, N = 5, 7, 9: " + " ".join(f"{by_modes([1.] * (N - 1), [h] * N, 0., N - 2):.1f}" for N in (5, 7, 9))
              + "; the four smallest frequencies of the chain without light at N = 9: " + " ".join(f"{v:.1e}" for v in slow), flush=True)
    print("        the last inner site s = N-2 by the sum over modes, N = 4, 6, 8, 10, 12, 14, 20, 30, 40: "
          + " ".join(f"{by_modes([1.] * (N - 1), [.6] * N, 0., N - 2):.2f}" for N in (4, 6, 8, 10, 12, 14, 20, 30, 40)), flush=True)


def stage_E():
    for N, a in ((2, .7), (3, .7), (4, .7), (2, 0.), (3, 0.), (4, 0.)):
        J, x = uneven(N, .6); d = []
        for s in range(N - 1):
            u, v = (np.linalg.eigvals(shifted(sparse(ham(J, x, a, [(Zs(s), e)]), N), N).toarray()) for e in (.4, -.4))
            c = np.abs(u[:, None] - v[None, :]); m, k = linear_sum_assignment(c); d.append(c[m, k].max())
        same = [a == 0 or (N - s) % 2 == 0 for s in range(N - 1)]
        check(f"E1 N={N} a={a}: the whole spectrum at epsilon = +0.4 against -0.4, s = 0..{N-2}: " + ", ".join(
              f"{v:.0e}{' (the same)' if e else ''}" for v, e in zip(d, same)), all((v < 1e-10) == e for v, e in zip(d, same)))
    for N in (3, 4, 5, 6):
        J, x = uneven(N, .6); row = []
        for s in range(N - 1):
            d2, d3 = orders(J, x, .7, s); j = 3 * s + 2 - N; rule = j % 2 == 1 and j >= 0
            row.append((s, j, rule, abs(d3) / d2.real))
        check(f"E2 N={N}: |third| over second order at s = 0..{N-2}: " + ", ".join(f"{r[3]:.1e}{' (allowed)' if r[2] else ''}" for r in row),
              all((r[3] > 1e-3) == r[2] and (r[2] or r[3] < 1e-10) for r in row))
    J, x = uneven(6, .6); o = [(branch(J, x, .7, 1, e) - branch(J, x, .7, 1, -e)) / 2 for e in (.1, .05)]
    print(f"      N=6 s=1, no third order: the odd part of the shift {o[0]:.2e} {o[1]:.2e} at e = .1 .05, ratio {o[0] / o[1]:.1f} (32 for a fifth order)", flush=True)


def bottleneck(ev):
    """the smallest radius at which every eigenvalue has its own partner lambda <-> -2 gamma - lambda"""
    c = np.abs(ev[:, None] + ev[None, :] + 2 * G); v = np.unique(c[c < .2]); lo, hi = 0, len(v) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if (maximum_bipartite_matching(sp.csr_matrix(c <= v[mid])) >= 0).all(): hi = mid
        else: lo = mid + 1
    return v[lo]


def stage_F():
    N = 5; J, x = uneven(N, .3)
    for a in (.3, 0.):
        spec = lambda extra: np.linalg.eigvals(shifted(sparse(ham(J, x, a, extra), N), N).toarray()) - 2 * G
        d0 = bottleneck(spec([])); small = np.inf
        near = lambda ev, c: " ".join(f"{v.real - c:+.2e}{v.imag:+.1e}i" for v in sorted(ev, key=lambda v: abs(v - c))[:4])
        ev = spec([]); print(f"      N=5 h=0.3 a={a}: pairing distance with no inner field {d0:.0e}; the four eigenvalues next to 0: {near(ev, 0)}; "
                             f"next to -2 gamma, from there: {near(ev, -2 * G)}", flush=True)
        for s in range(N - 1):
            r = [bottleneck(spec([(Zs(s), e)])) for e in (.1, .03, .01)]; small = min(small, min(r))
            f = integral(J, x, a, s, tol=1e-5)[0]
            print(f"        s={s}: {r[0]:.2e} {r[1]:.2e} {r[2]:.2e} at e = .1 .03 .01; the far end's e^2 term at .01: {f * 1e-4:.2e}", flush=True)
        ev = spec([(Zs(1), .01)]); print(f"        s=1, e=.01: next to 0: {near(ev, 0)}; next to -2 gamma, from there: {near(ev, -2 * G)}; W's own {branch(J, x, a, 1, .01):+.2e}", flush=True)
        alone = np.abs(ev[:, None] + ev[None, :] + 2 * G).min(1); i = alone.argmax()
        print(f"        s=1, e=.01: the eigenvalue farthest from any partner is {ev[i].real:.3f}{ev[i].imag:+.3f}i, by {alone[i]:.2e}", flush=True)
        check(f"F  a={a}: the smallest broken distance {small:.0e} stands {small / d0:.0e} times above the unbroken one", small > 1e3 * d0)


def arnoldi(J, h, a, s, e, m):
    N = len(h); d = 2 ** N; H = sparse(ham(J, h, a, [(Zs(s), e)]), N); A = sparse({Ys(0): 1}, N); HT, AT = H.T.tocsr(), A.T.tocsr()

    def K(v):
        X = v.reshape(d, d)
        return (-1j * (H @ X - (HT @ X.T).T) + G * ((AT @ (A @ X).T).T + X)).ravel()
    Q = np.zeros((m + 1, d * d), complex); t = np.zeros((m + 1, m), complex); Q[0] = unit_W(J, h, a, N)
    for j in range(m):
        w = K(Q[j])
        for _ in range(2):
            c = Q[:j + 1].conj() @ w; w -= c @ Q[:j + 1]; t[:j + 1, j] += c
        t[j + 1, j] = np.linalg.norm(w); Q[j + 1] = w / t[j + 1, j]
    ev, X = np.linalg.eig(t[:m, :m]); i = np.argmax(np.abs(X[0]) / np.linalg.norm(X, axis=0))
    return ev[i].real


def stage_G():
    for s in (0, 1):
        for e in (.1, .3):
            row = []
            for N, m in ((5, 160), (6, 240), (7, 260), (8, 260 if (s, e) == (1, .3) else 170)):    # that one converges slowest
                J, x = [1.] * (N - 1), [.6] * N
                v, u = arnoldi(J, x, 1., s, e, m) / e ** 2, arnoldi(J, x, 1., s, e, 2 * m // 3) / e ** 2
                row.append(f"N={N} {v:.3f} (step {abs(v - u):.0e})")
            print(f"      h=0.6 a=J=1 s={s} e={e}: far end's shift over e^2: " + ", ".join(row), flush=True)


def stage_H():
    def share(how, N, back, h):
        """r_s for J = a = 1"""
        J, x = [1.] * (N - 1), [h] * N
        return how(J, x, 1., N - back) / weight(J, x, 1., N - back)
    show = lambda v: " ".join(f"{x:.1e}" for x in v); worst = 0
    for back, below, above, short, far, Ns, cut in ((2, (.30, .32, .33), (.34, .35, .42), range(6, 31, 2), 40, range(6, 41, 2), 24),
                                                    (3, (.15, .18), (.23, .30), range(6, 17, 2), None, range(6, 19, 2), 12)):
        for h in below + above:
            name, limit = f"s = N-{back}, h/J = {h}", f"1/{2 * back - 1}"
            some = [N for N in short if N <= (22 if back == 2 else 12)]
            for N in some:                                       # the two routes, wherever the cancelling sum has digits left
                v = share(by_modes, N, back, h)
                if v * weight([1.] * (N - 1), [h] * N, 1., N - back) > 1e4 * by_modes.floor: worst = max(worst, abs(v / share(by_solve, N, back, h) - 1))
            if h in below:
                N1 = list(short) + ([far] if far else []); v = [share(by_solve, N, back, h) for N in N1]
                print(f"      {name}: over w_s at N = {short[0]}, {short[1]}, .., {short[-1]}{f', {far}' if far else ''}: {show(v)}", flush=True)
                check(f"H  {name} below {limit}: it falls from each of these lengths to the next, at the least by a factor "
                      f"{min(x / y for x, y in zip(v, v[1:])):.1f}", all(y < x for x, y in zip(v, v[1:])))
            else:
                v = [share(by_modes, N, back, h) for N in Ns]; early, late = [x for N, x in zip(Ns, v) if N <= cut], [x for N, x in zip(Ns, v) if N > cut]
                print(f"      {name}: over w_s at N = 6, 8, .., {Ns[-1]}: {show(v)}", flush=True)
                check(f"H  {name} above {limit}: the smallest value at N = {cut + 2}..{Ns[-1]} is {min(late) / min(early):.2f} times the smallest up to N = {cut} "
                      f"(asked: more than half), the largest {max(late) / min(late):.2f} times the smallest there", min(late) > .5 * min(early))
    check(f"H  the solve against the sum over sets of modes, all these h/J, N up to 22 and 12, where the sum stands 10^4 roundings above zero: "
          f"worst relative deviation {worst:.0e}", 0 < worst < 1e-3)
    # with a solve that leaves the residual r the two differ by r.y, so the distance grows as the value falls: 5e-4 at the smallest one
    # (s = N-2, h = .3, N = 40: 1.2e-28), 5e-6 and less for the iterated solves; one pass of those instead of three gave up to 3e4
    check(f"H  every value by the solve, down to the smallest: read at the light as a square and at the block as a scalar product, worst relative "
          f"distance {by_solve.apart:.0e}", 0 < by_solve.apart < 1e-2)
    N, s, dt = 60, 58, .02; read = {}
    for h in (.30, .42):                                         # the amplitude of (3) itself, over time
        C, idx = chain([1.] * (N - 1), [h] * N, 1.), range(2 * s + 1, 2 * N + 1)
        u = np.array([h ** (p // 2 - s) if p % 2 == 0 else 0. for p in idx]); E = np.zeros((2 * N + 1, len(idx) - 1))
        E[list(idx)] = null_space(u[None, :]); U, X, d = expm(C * dt), E, []
        for _ in range(2001): d.append(np.linalg.det(E.T @ X)); X = U @ X
        d = np.array(d); w = np.array([1] + [4, 2] * 999 + [4, 1])
        read[h] = np.abs(d[1500:]).max(), 4 * dt / 3 * (w @ np.abs(d)), 4 * dt / 3 * (w @ d)
    check("H  N = 60, s = 58, the amplitude of (3) up to t = 40: " + "; ".join(
          f"h/J = {h}: largest size after t = 30 {b:.0e}, four times the integral of its size {c:.2f}, with its signs {e:.1e}" for h, (b, c, e) in read.items()),
          all(b < 1e-4 and c > 1 for b, c, _ in read.values()) and abs(read[.30][2]) < 1e-4 and read[.42][2] > 4e-3)


def stage_I():
    def far(u, v):
        c = np.abs(u[:, None] - v[None, :]); r, k = linear_sum_assignment(c); return c[r, k].max()
    for N, a, lit in ((2, .3, "Y"), (3, .3, "Y"), (4, .3, "Y"), (4, 0., "Y"), (2, .3, "Z"), (3, .3, "Z"), (4, .3, "Z")):
        J, x = uneven(N, .6); d = 2 * N + 1; place, jump = (1, Ys(0)) if lit == "Y" else (0, Zs(0))
        sums = lambda mu, odd=0: np.array([sum(mu[i] for i in range(d) if b >> i & 1) for b in range(2 ** d) if bin(b).count("1") % 2 == odd])
        full = np.linalg.eigvals(shifted(sparse(ham(J, x, a), N), N, jump).toarray()) - 2 * G
        mu = np.linalg.eigvals(chain(J, x, a, place))
        even, odd, off = far(sums(mu), full), far(sums(mu, 1), full), far(sums(np.linalg.eigvals(chain(J, [x[0] * 1.01] + x[1:], a, place))), full)
        check(f"I  N={N} a={a} light {lit}: the {4 ** N} sums over an even number of the {d} chain modes against the eigenvalues of L: "
              f"{even:.0e}; with h_0 one percent off {off:.0e}; over an odd number {odd:.0e}",
              even < 1e-6 * off and (odd < 1e-6 * off if lit == "Y" else odd > 1e3 * even))


STAGES = {"A": stage_A, "B": stage_B, "C": stage_C, "D": stage_D, "E": stage_E, "F": stage_F, "G": stage_G, "H": stage_H, "I": stage_I}

if __name__ == "__main__":
    if len(sys.argv) > 1:
        for name in sys.argv[1:]:
            STAGES[name]()
        raise SystemExit
    order, running, out, failed = list("GDHBCEFAI"), {}, {}, False
    while order or running:
        while order and len(running) < 4:
            n = order.pop(0)
            running[n] = subprocess.Popen([sys.executable, __file__, n], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                          text=True, encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"})
        for n, p in list(running.items()):
            try:
                out[n] = p.communicate(timeout=.2)[0]
            except subprocess.TimeoutExpired:
                continue
            failed |= p.returncode != 0
            del running[n]
    text = "\n".join(f"== Stage {n}\n{out[n].rstrip()}" for n in sorted(out)) + f"\n\n{'FAILED' if failed else 'ALL PASS'}\n"
    path = Path(__file__).resolve().parent / "results" / "ising_cascade_one_lit_end.txt"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(text)
    raise SystemExit(1 if failed else 0)
