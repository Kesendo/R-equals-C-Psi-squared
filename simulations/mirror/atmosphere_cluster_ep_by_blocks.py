"""Where the atmosphere cluster's pairs meet on the real axis, block by block (N = 5 and 6).

XX+YY chain, H = J * sum(XX + YY), J = 0.075, rates gamma_l = 0.05 * (1 + eps * u_l) with
u the mean-zero parabola of atmosphere_cluster_ep.py. L splits into blocks (p, q), p and q
the numbers of excitations on the two sides, and a mirror-symmetric rate profile splits
each block into two halves under the reflection of the chain.

What is read, each from the block itself and never from cond(V) at a distance:
  - N = 5: between eps = -0.34 and -0.33 twelve blocks turn one conjugate pair each into
    two real levels. The pair lies in ONE reflection half, |Im|^2 is linear in eps* - eps,
    and at eps* the double level has one eigenvector: a second-order exceptional point.
  - N = 6: the two levels of a pair lie in OPPOSITE halves. Each half's imaginary part
    changes sign, so the two pass through each other, and the double level has two
    eigenvectors: no exceptional point.
  - Why: the sign (-1)^(sum of occupied sites) with complex conjugation maps L to itself.
    Under the reflection it changes by (-1)^((p+q)(N-1)): at odd N it keeps each half, at
    even N and odd p + q it exchanges the two.

Every block is written in the basis in which that sign makes it a real matrix, so a level
is exactly real or exactly one of a conjugate pair. Runs in a few seconds; exit code 1 if
a check fails.
"""
import itertools
import sys

import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
J, GAMMA0 = 0.075, 0.05
failures = []


def check(ok, text):
    print(("PASS  " if ok else "FAIL  ") + text)
    if not ok:
        failures.append(text)


def profile(n):
    u = (np.arange(n) - (n - 1) / 2) ** 2
    u = u - u.mean()
    return u / np.abs(u).max()


class Block:
    """The block of |a><b| with p occupied sites in a and q in b."""

    def __init__(self, n, p, q):
        self.n, self.p, self.q = n, p, q
        kets, bras = (list(itertools.combinations(range(n), k)) for k in (p, q))
        states = [(a, b) for a in kets for b in bras]
        index = {s: i for i, s in enumerate(states)}

        def hops(s):
            return [tuple(sorted(set(s) - {x} | {y})) for x in s for y in (x - 1, x + 1)
                    if 0 <= y < n and y not in s]

        d = len(states)
        self.hop, self.light, self.mirror = np.zeros((d, d)), np.zeros((d, n)), np.zeros(d, int)
        for (a, b), i in index.items():
            for a2 in hops(a):
                self.hop[index[a2, b], i] += 2 * J
            for b2 in hops(b):
                self.hop[index[a, b2], i] -= 2 * J
            self.light[i, list(set(a) ^ set(b))] = -2.0
            self.mirror[i] = index[tuple(sorted(n - 1 - x for x in a)), tuple(sorted(n - 1 - x for x in b))]
        self.sign = np.array([(sum(a) + sum(b)) % 2 for a, b in states])

    def matrix(self, eps):
        """L on the block as a real matrix: the entry between two sign classes is +-hop."""
        rates = GAMMA0 * (1 + eps * profile(self.n))
        return np.diag(self.light @ rates) + self.hop * (self.sign[None] - self.sign[:, None])

    def half(self, parity):
        """A real basis of the reflection half in the basis of matrix(), or None where the sign
        turns under the reflection and the half has no such basis."""
        turn = 1 - 2 * (self.sign ^ self.sign[self.mirror])
        if len(set(turn)) > 1 or turn[0] < 0:
            return None
        d = len(self.sign)
        w, v = np.linalg.eigh((np.eye(d) + parity * np.eye(d)[self.mirror]) / 2)
        return v[:, w > 0.5]

    def complex_half(self, parity, eps):
        """The same half from the complex L, for any block."""
        d = len(self.sign)
        w, v = np.linalg.eigh((np.eye(d) + parity * np.eye(d)[self.mirror]) / 2)
        v = v[:, w > 0.5]
        rates = GAMMA0 * (1 + eps * profile(self.n))
        return v.T @ (np.diag(self.light @ rates) - 1j * self.hop) @ v


def real_levels(m):
    return int((np.linalg.eigvals(m).imag == 0).sum())


def eigenvectors_of(m, level, near=1e-9):
    """How many eigenvectors a level has: singular values of m - level below `near`, and the next one."""
    s = np.linalg.svd(m - level * np.eye(len(m)), compute_uv=False)
    k = int((s < near).sum())
    return k, s[-1 - k]


def level_near(m, centre):
    w = np.linalg.eigvals(m)
    return w[np.argmin(np.abs(w - centre))]


def five():
    print("N = 5")
    blocks = {(p, q): Block(5, p, q) for p in range(6) for q in range(6)}
    before = {k: real_levels(b.matrix(-0.34)) for k, b in blocks.items()}
    after = {k: real_levels(b.matrix(-0.33)) for k, b in blocks.items()}
    gain = {k: after[k] - before[k] for k in blocks if after[k] != before[k]}
    print("   real levels of the whole L:", sum(before.values()), "at eps = -0.34,", sum(after.values()), "at -0.33")
    print("   blocks that gain:", gain)
    check(len(gain) == 12 and set(gain.values()) == {2},
          "between eps = -0.34 and -0.33 twelve blocks gain two real levels each, and no block loses one")
    points = []
    for key in gain:
        b = blocks[key]
        halves = [v for v in (b.half(1), b.half(-1)) if v is not None]
        moved = [v for v in halves if real_levels(v.T @ b.matrix(-0.33) @ v) - real_levels(v.T @ b.matrix(-0.34) @ v) == 2]
        if len(halves) != 2 or len(moved) != 1:
            points.append((key, None))
            continue
        v = moved[0]
        half = lambda eps: v.T @ b.matrix(eps) @ v
        lo, hi, start = -0.34, -0.33, real_levels(half(-0.34))
        while np.nextafter(lo, 0) < hi:
            mid = (lo + hi) / 2
            if mid in (lo, hi):
                break
            lo, hi = (mid, hi) if real_levels(half(mid)) == start else (lo, mid)
        w = np.linalg.eigvals(half(hi))                       # just past the point: the two new real levels are the closest pair of real ones
        real = np.sort(w[w.imag == 0].real)
        k = int(np.argmin(np.diff(real)))
        level = (real[k] + real[k + 1]) / 2
        law = []
        for d in (1e-4, 1e-6):
            x = level_near(half(hi - d), level + 1j * 0.0078 * d ** 0.5)
            law.append(x.imag ** 2 / d)
        points.append((key, hi, level, law, *eigenvectors_of(half(hi), level)))
    found = [x for x in points if x[1] is not None]
    check(len(found) == 12, "in each of the twelve the pair lies in one reflection half")
    if found:
        eps = [x[1] for x in found]
        print(f"   eps* = {np.mean(eps):.12f}, spread over the blocks {max(eps) - min(eps):.1e}")
        print("   levels:", sorted({round(float(x[2]), 7) for x in found}))
        check(max(eps) - min(eps) < 1e-11, "the twelve meet at one eps*")
        check(all(abs(x[3][1] / x[3][0] - 1) < 0.01 and x[3][1] > 0 for x in found),
              f"|Im|^2/(eps* - eps) is the same at distance 1e-4 and 1e-6 to a percent: {found[0][3][1]:.4e}")
        check(all(x[4] == 1 and x[5] > 1e-4 for x in found),
              f"at eps* each double level has one eigenvector (next singular value {min(x[5] for x in found):.1e} or more)")


def six():
    print("N = 6")
    keys = [(p, q) for p in range(1, 6) for q in range(1, 6) if (p + q) % 2]
    pairs = 0
    crossed, two, at = [], [], []
    for key in keys:
        b = Block(6, *key)
        if b.half(1) is not None:
            crossed.append(False)
            continue
        for centre in (-0.2094, -0.3906):
            def im(parity, eps):
                x = level_near(b.complex_half(parity, eps), centre)
                return x if abs(x.real - centre) < 2e-3 and abs(x.imag) < 2e-4 else None
            ends = [im(s, e) for s in (1, -1) for e in (-0.836, -0.833)]
            if any(x is None for x in ends):
                continue
            pairs += 1
            i = [x.imag for x in ends]
            crossed.append(i[0] * i[1] < 0 and i[2] * i[3] < 0 and i[0] * i[2] < 0)
            lo, hi = -0.836, -0.833
            for _ in range(46):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if im(1, mid).imag * i[0] > 0 else (lo, mid)
            level = level_near(b.complex_half(1, hi), centre)
            two.append(eigenvectors_of(b.matrix(hi).astype(complex), level.real))
            at.append(hi)
    print(f"   blocks with p + q odd that hold a pair of the cluster: {pairs} pairs, eps* = {np.mean(at) if at else float('nan'):.10f}")
    check(pairs == 16, "the cluster's sixteen pairs are found, all in blocks with p + q odd")
    check(bool(crossed) and all(crossed),
          "in every pair the two levels lie in opposite reflection halves and each one's imaginary part changes sign")
    check(bool(at) and max(at) - min(at) < 1e-9, "all sixteen cross at one eps*")
    check(bool(two) and all(k == 2 and nxt > 1e-5 for k, nxt in two),
          "at eps* each double level has two eigenvectors: the two pass through each other")


def reason():
    print("the sign and the reflection")
    wrong = []
    for n in (3, 4, 5, 6):
        for p in range(n + 1):
            for q in range(n + 1):
                b = Block(n, p, q)
                turn = set(1 - 2 * (b.sign ^ b.sign[b.mirror]))
                if turn != {(-1) ** ((p + q) * (n - 1))}:
                    wrong.append((n, p, q))
                if np.any(b.hop[b.sign[:, None] == b.sign[None]]):
                    wrong.append((n, p, q, "hop"))
    check(not wrong, "every hop turns the sign, and the reflection turns it by (-1)^((p+q)(N-1)), N = 3 to 6")


if __name__ == "__main__":
    five()
    six()
    reason()
    print("ALL CHECKS PASS" if not failures else f"{len(failures)} CHECK(S) FAILED")
    sys.exit(1 if failures else 0)
