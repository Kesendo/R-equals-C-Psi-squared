#!/usr/bin/env python3
"""Gate of docs/proofs/PROOF_LENS_FOLLOWS_M.md: when the lens vector is an eigenvector of M.

K is the (1,1) block of the dephased Heisenberg chain, M its (0,1) block. The lens vector is the
dominant singular vector of K's slowest non-stationary eigenmatrix. Magnitudes are compared.

  A1  Theorem A on both concentrator profiles: the top limit rate is distinct, its weight unique,
      K's slowest rate tends to it, and the deviation 1 - overlap falls as 1/J^4
  A2  one integer profile per N = 3..7 where every limit rate is distinct and no two weights tie,
      the forced ties of the proof aside: the corollary's witness
  A3  equal light: the top limit rate ties at -4g(1 - 1/N); at N = 5, J = g no mode of M matches
  B1  Theorem B: a bright end site, partner M's fastest mode at three couplings, deviation as
      1/h^4; rate * h / 4J^2 -> -N/(N-1) for N = 3..7
  B2  a bright centre at N = 5, equal rates: equal weight on the four other sites, none on it
  C   Theorem C: dark chain, bright end: the quarter wave as 1/h^2, M's slowest mode as 1/h^4,
      and the rate, for N = 3..8
  D   the printed rows against the closed-form waves
  E   the N = 5 IBM row over J, both members of a complex pair

An exponent is read from the deviation at x, 2x and 4x; it must be within 1 of the law and closer
at the second step than at the first. Limit rates are called equal when they agree to 9 decimals.

Run: python simulations/dynamics/lens_follows_m_gate.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import framework as fw  # noqa: E402

IBM = [2.336, 0.099, 0.050, 0.072, 0.051]
F9 = [0.344] + [0.001] * 6
results: list[bool] = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{'   ' + detail if detail else ''}")


def mag(v):
    a = np.abs(v)
    return a / np.linalg.norm(a, axis=0)


def m_modes(g, J):
    w, V = np.linalg.eig(fw.weight_block_build(len(g), 0, 1, J, np.asarray(g, float), delta=1.0))
    o = np.argsort(-w.real)
    return w[o], V[:, o]


def lens(g, J, right=False):
    """Slowest non-zero eigenvalue of K, its dominant singular vector, its singular values. On a
    complex pair the right vector of one member is the left vector of the other."""
    n = len(g)
    w, X = np.linalg.eig(fw.weight_block_build(n, 1, 1, J, np.asarray(g, float), delta=1.0))
    o = np.argsort(-w.real)
    U, S, Vh = np.linalg.svd(X[:, o[1]].reshape(n, n))
    return w[o[1]], Vh[0] if right else U[:, 0], S


def partner(g, J, right=False):
    """(index of M's best matching mode counted from the slowest, deviation 1 - overlap)."""
    _, V = m_modes(g, J)
    _, u, _ = lens(g, J, right)
    dev = 0.5 * np.sum((mag(V) - mag(u)[:, None]) ** 2, axis=0)
    k = int(np.argmin(dev))
    return k, float(dev[k])


def limit_modes(g):
    """Every (limit rate, omega, weights, left indices) of Theorem A, from u and g alone."""
    n = len(g)
    g = np.asarray(g, float)
    l = np.arange(n) + 0.5
    u = np.array([np.cos(np.pi * k * l / n) for k in range(n)])
    u /= np.linalg.norm(u, axis=1)[:, None]
    lam = 2 - 2 * np.cos(np.pi * np.arange(n) / n)
    G = u ** 2 @ g
    groups: dict[float, list] = {}
    for j in range(n):
        for k in range(n):
            groups.setdefault(round(lam[j] - lam[k], 9) + 0.0, []).append((j, k))
    out = []
    for om, pairs in groups.items():
        amp = np.array([u[j] * u[k] for j, k in pairs])
        D = 4 * (amp * g) @ amp.T - 2 * np.diag([G[j] + G[k] for j, k in pairs])
        d, C = np.linalg.eigh(D)
        out += [(d[i], om, np.abs(C[:, i]), [j for j, _ in pairs]) for i in range(len(pairs))]
    out.sort(key=lambda t: -t[0])
    return out, u


def law(name, devs, p=4):
    e = [float(np.log2(devs[i] / devs[i + 1])) for i in range(2)]
    check(name, abs(e[1] - p) < abs(e[0] - p) < 1, "deviation "
          + ", ".join(f"{d:.2e}" for d in devs) + f"; exponents {e[0]:.4f}, {e[1]:.4f}")


def differ(a, b) -> bool:
    return round(float(a), 9) != round(float(b), 9)


def main() -> int:
    print("A1  large J, the two concentrator profiles")
    for name, g in (("IBM", IBM), ("F9", F9)):
        modes, u = limit_modes(g)
        kept = [m for m in modes if m[1] >= 0]             # omega and -omega are one pair
        d, om, c, left = kept[1]                           # kept[0] is the stationary one
        c2 = np.sort(c)[::-1]
        j = left[int(np.argmax(c))]
        print(f"        limit rate {d:.6f} at omega {om:.4f}, next {kept[2][0]:.6f}; weights "
              f"{np.round(c2[:3], 4)}; partner u_{j}")
        check(f"{name}: top rate distinct, largest weight unique",
              differ(d, kept[2][0]) and differ(c2[0], c2[1]))
        Js = (10., 20., 40.)
        law(f"{name}: K's slowest rate -> the limit rate", [abs(lens(g, J)[0].real - d) for J in Js], 2)
        law(f"{name}: lens vector -> u_{j}",
            [0.5 * float(np.sum((mag(lens(g, J)[1]) - np.abs(u[j])) ** 2)) for J in Js])
        law(f"{name}: lens vector -> M's mode", [partner(g, J)[1] for J in Js])

    print("A2  one witness profile per N")
    for n in range(3, 8):
        g = [3, 7, 1, 12, 5, 20, 9][:n]
        modes, _ = limit_modes(g)
        kept = [m for m in modes if m[1] >= 0]             # omega and -omega are one pair
        flat = [m for m in kept if m[1] == 0 and abs(m[0] + 4 * np.mean(g)) < 1e-9]
        check(f"N={n}: flat pair present iff N is even, and not the slowest",
              len(flat) == (n % 2 == 0) and modes[1][0] > -4 * np.mean(g))
        rates = np.sort([m[0] for m in kept])
        gap = float(np.diff(rates).min())
        ties = []
        for m in kept[1:]:
            if any(m is f for f in flat):
                continue
            c = m[2]
            if m[1] == 0 and n % 2 == 0:                   # c_0 = c_{N/2}, forced; count them once
                c = np.array([x for x, j in zip(c, m[3]) if j != n // 2])
            if len(c) > 1:
                ties.append(np.diff(np.sort(c)).min())
        if n % 2 == 0:
            check(f"N={n}: c_0 below the largest weight in the slowest mode",
                  modes[1][1] != 0 or modes[1][2][modes[1][3].index(0)] < 0.99 * modes[1][2].max())
        check(f"N={n} rates {g}", gap > 1e-6 and min(ties) > 1e-6,
              f"smallest rate gap {gap:.4f}, smallest weight gap {min(ties):.4f}")

    print("A3  equal light")
    for n in range(3, 8):
        modes, _ = limit_modes([1.0] * n)
        top = [m for m in modes[1:] if abs(m[0] + 4 * (1 - 1 / n)) < 1e-12]
        check(f"N={n}: the top limit rate is tied", len({abs(m[1]) for m in top}) > 1
              and abs(modes[1][0] + 4 * (1 - 1 / n)) < 1e-12, f"{len(top)} modes at -4(1-1/N)")

    best = min(partner([1.0] * 5, 1.0)[1], partner([1.0] * 5, 1.0, right=True)[1])
    check("N=5, J = gamma: no mode of M matches", f"{best:.2f}" == "0.28", f"best deviation {best:.4f}")

    print("B1  a bright end site")
    rest = [0.9, 0.4, 1.3, 0.6]
    for J in (0.3, 1.0, 3.0):
        hs = [x * (1 + J * J) for x in (50., 100., 200.)]
        k = [partner([h] + rest, J)[0] for h in hs]
        check(f"J={J}: partner is M's fastest mode", k == [4, 4, 4])
        law(f"J={J}: deviation", [partner([h] + rest, J)[1] for h in hs])
    for n in range(3, 8):
        r = [lens([h] + (rest * 2)[:n - 1], 1.0)[0].real * h / 4 for h in (100., 200., 400.)]
        law(f"N={n}: rate * h / 4J^2 -> -{n}/{n - 1}", [abs(x + n / (n - 1)) for x in r], 1)

    print("B2  a bright centre")
    w, X = np.linalg.eig(fw.weight_block_build(5, 1, 1, 1.0, np.array([0.9, 0.9, 1e4, 0.9, 0.9]), delta=1.0))
    x = X[:, np.argsort(-w.real)[1]].reshape(5, 5)
    x = x / x[0, 0]
    check("the diagonal is 1, 1, 0, -1, -1", [f"{v.real:.3f}" for v in np.diag(x)[[0, 1, 3, 4]]]
          == ["1.000", "1.000", "-1.000", "-1.000"] and f"{abs(x[2, 2]):.3f}" == "0.000")

    print("C   a bright end on a dark chain")
    for n in range(3, 9):
        hs = (50., 100., 200.)
        q = mag(np.sin(np.pi * np.arange(n) / (2 * n - 1)))
        dark = [0.0] * (n - 1)
        law(f"N={n}: lens vector -> quarter wave",
            [0.5 * float(np.sum((mag(lens([h] + dark, 1.0)[1]) - q) ** 2)) for h in hs], 2)
        ks = [partner([h] + dark, 1.0) for h in hs]
        check(f"N={n}: partner is M's slowest mode", [k for k, _ in ks] == [0, 0, 0])
        law(f"N={n}: lens vector -> M's mode", [d for _, d in ks])
        k2 = 4 / (2 * n - 1) * np.sin((2 * np.arange(1, n) - 1) * np.pi / (2 * n - 1)) ** 2
        lo, hi = np.sort(k2)[:2]
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if 1 + np.sum(k2 / (k2 - mid)) < 0 else (lo, mid)
        law(f"N={n}: rate * h / 4J^2 -> -{lo:.6f}",
            [abs(lens([h] + dark, 1.0)[0].real * h / 4 + lo) for h in hs], 2)

    print("D   the printed rows against the waves")
    row7 = np.array([0.118, 0.332, 0.481, 0.535, 0.482, 0.334, 0.119])
    row5 = np.array([0.099, 0.239, 0.428, 0.572, 0.651])
    u6 = np.abs(limit_modes(F9)[1][6])
    q = mag(np.sin(np.pi * np.arange(5) / 9))
    check("N=7: |u_6|", f"{mag(row7) @ u6:.6f}" == "0.999998", f"{np.round(u6, 3)}")
    check("N=5: quarter wave, sites 1 to 4", f"{mag(row5[1:]) @ mag(q[1:]):.4f}" == "0.9999", f"{np.round(q, 3)}")
    check("N=5: quarter wave, all sites", f"{mag(row5) @ q:.3f}" == "0.995")

    v = mag(lens([3.0] + [0.001] * 4, 1.0)[1])
    check("N=5: equal dark sites give the gradient too", [f"{x:.3f}" for x in v]
          == ["0.076", "0.235", "0.429", "0.574", "0.652"])

    top = {h: int(np.argmax(np.abs(lens([h] + [0.001] * 4, 1.0)[1]))) for h in (1.3, 1.4, 1000., 1500.)}
    check("same dark sites, largest site as the end brightens: centre, far end, far end, bright site",
          top == {1.3: 2, 1.4: 4, 1000.: 4, 1500.: 0}, str(top))

    print("E   the N = 5 IBM row over J")
    Js = np.round(np.arange(0.10, 5.001, 0.05), 2)
    worst, seen = 0.0, {}
    for J in Js:
        pair = abs(lens(IBM, J)[0].imag) > 1e-6
        a, b = partner(IBM, J), partner(IBM, J, right=True)
        worst = max(worst, a[1], b[1])
        seen[float(J)] = (pair, sorted({a[0], b[0]}))
    check(f"{len(Js)} couplings: overlap with some mode of M at least 0.9998", 1 - worst >= 0.9998,
          f"smallest {1 - worst:.6f}")
    check("fastest mode up to 0.30, slowest from 0.35 to 1.40",
          all(seen[J] == (False, [4 if J < 0.33 else 0]) for J in seen if J <= 1.4))
    check("complex pair with two partners from 1.45 to 2.00, and only there",
          all((seen[J] == (True, [0, 1])) == (1.45 <= J <= 2.0) for J in seen))
    check("slowest mode from 2.05 to 5", all(seen[J] == (False, [0]) for J in seen if J > 2.0))
    print(f"\n{sum(results)} PASS, {len(results) - sum(results)} FAIL")
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
