#!/usr/bin/env python3
"""EQ-024: what random product starts carry, size by size, what the best starts found at N=5 carry, and which
starts the states of one and two qubits cannot tell from blind ones.

The channel is the one of eq024_j_channel_capacity.py: Heisenberg chain with J = 1, the same light
0.05 on every qubit, readings at t = 0.5, 1.0, ..., 3.0 (purity, <Z> and <X> of each qubit, CPsi of
each pair), spread 0.02 per bond, noise 0.01, the power split over the directions by waterfilling.

Route. The expectation values of the 4^N letter strings obey a real linear equation, dr/dt = M r, and
the readings need only the strings of at most two letters. These are carried back once, together with
their exact derivative by each bond. A start is then one vector of numbers, and thousands of starts
cost seconds. At N=5 and N=6 the first line holds this route against the 80 stored starts of
eq024_f71_optimality_svd.py and eq024_f71_optimality_n6.py. Those took differences with a step of 1e-4 in J;
the 2e-6 between them and the exact derivative is that step (it grows ninefold when the step is tripled).

Random product starts, Bloch angles uniform in [0, pi] and [0, 2 pi) as in the older scripts:
  mirror   F71-symmetric, the same read from either end (a b c b a)
  free     every qubit drawn on its own
  apart    even N only: mirror, but the two middle qubits drawn each on its own
The difference between two kinds is split in two. "Total": the difference if every start's squared
response, summed over the directions, were spread evenly over them. "Unevenness": the rest, what each
kind loses because its response is not even.

Up to N=5 one more line: the derivatives of all strings of at most two letters by each bond, at the six times,
as one linear map of the start. What it takes to zero, these readings cannot tell from a blind start.

At N=4 two lines on a start that hardly answers although it is far from every blind pure one. At N=5 one line on
the light in place of the bonds, and the starts found, with the weight of each number of excitations and the share
of each kind of reading in the squared response.

Usage (prints only; the stored run is results/eq024_capacity_by_size.txt, made with the argument 34567):
  python simulations/eq024_capacity_by_size.py [sizes]       default 3456, half a minute; 7 adds a few minutes
  python simulations/eq024_capacity_by_size.py climb FILE    search again for good starts at N=5, write FILE
The starts found that way are in results/eq024_capacity_by_size.json; every run evaluates them anew.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

RESULTS = Path(__file__).parent / "results"
GAMMA, STEP, N_TIMES, SPREAD, NOISE = 0.05, 0.5, 6, 0.02, 0.01
DRAWS, SEED = 4000, 24
APRIL = [[3.02, 5.30], [1.14, 0.62], [3.26, 1.72], [1.14, 0.62], [3.02, 5.30]]   # best of eq024_refinement, rounded

LIGHT = [21.39, 4.53, 3.22, 2.83, 1.44]     # the same readings by the five rates at |+>^5, GAMMA_AS_SIGNAL.md section 5

LETTERS = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
PAIRS_OF_LETTERS = [np.kron(p, q) for p in LETTERS for q in LETTERS]
HEISENBERG = sum(np.kron(p, p) for p in LETTERS[1:])
# d<s>/dt = <i [h, s]> on one bond, row s, as numbers in front of the 16 two-letter strings
BOND = np.array([[(np.trace(u @ (1j * (HEISENBERG @ s - s @ HEISENBERG))) / 4).real for u in PAIRS_OF_LETTERS]
                 for s in PAIRS_OF_LETTERS])


def waterfill(gain, power):
    """gain: (m, directions), falling. The power is split over as many directions as get a share that is not negative."""
    bits, waiting = np.zeros(len(gain)), np.ones(len(gain), bool)
    for used in range(gain.shape[1], 0, -1):
        level = (power + (1 / gain[:, :used]).sum(1)) / used
        share = level[:, None] - 1 / gain[:, :used]
        fits = waiting & (share >= 0).all(1)
        bits[fits] = 0.5 * np.log2(1 + share[fits] * gain[fits, :used]).sum(1)
        waiting &= ~fits
    return bits


class Channel:
    """The readings of one chain length as linear maps of the start, with their derivatives by each bond."""

    def __init__(self, n, gamma=GAMMA):
        self.n, dim = n, 4 ** n
        letter = np.array([(np.arange(dim) >> (2 * (n - 1 - q))) & 3 for q in range(n)])
        bonds = [sp.kron(sp.kron(sp.identity(4 ** b), sp.csr_matrix(BOND)), sp.identity(4 ** (n - 2 - b)),
                         format="csr") for b in range(n - 1)]
        light = -2 * gamma * ((letter == 1) | (letter == 2)).sum(0)
        back = (sum(bonds) + sp.diags(light)).T.tocsr()
        back_bond = [b.T.tocsr() for b in bonds]
        short = np.where((letter > 0).sum(0) <= 2)[0]
        k = len(short)

        def apply(s):                       # block 0: the short strings; block 1 + b: their derivative by bond b
            out = back @ s
            for b in range(n - 1):
                out[:, k * (b + 1):k * (b + 2)] += back_bond[b] @ s[:, :k]
            return out

        state = np.zeros((dim, k * n))
        state[short, np.arange(k)] = 1
        parts = int(np.ceil(abs(back).sum(0).max() * STEP / 8))
        self.maps = np.empty((N_TIMES, n, k, dim))
        for t in range(N_TIMES):
            for _ in range(parts):          # Taylor series of the step, summed until nothing is added any more
                term, total, j = state, state.copy(), 0
                while np.abs(term).max() > 1e-17:
                    j += 1
                    term = apply(term) * (STEP / parts / j)
                    total += term
                state = total
            self.maps[t] = state.T.reshape(n, k, dim)

        place = {int(s): i for i, s in enumerate(short)}
        at = lambda *letters: place[sum(a << (2 * (n - 1 - q)) for q, a in letters)]
        self.single = np.array([[at((q, a)) for a in (1, 2, 3)] for q in range(n)])
        self.double = np.array([[at((i, a), (j, b)) for a in range(4) for b in range(4)]
                                for i in range(n) for j in range(i + 1, n)])
        upper = zip(*np.triu_indices(4, 1))
        self.offdiag = np.array([[u[a, b] / 4 for u in PAIRS_OF_LETTERS] for a, b in upper])

    def answers(self, starts):
        """starts: (4^N, m) expectation values. Returns the derivative of every reading by every bond,
        (m, times x readings, bonds), at each time first the purities, then <Z>, <X>, CPsi."""
        n, m, k = self.n, starts.shape[1], self.maps.shape[2]
        v = (self.maps.reshape(-1, self.maps.shape[3]) @ starts).reshape(N_TIMES, n, k, m)
        p, d = v[:, 0], v[:, 1:]
        x, dx = p[:, self.single], d[:, :, self.single]             # (time, site, xyz, m), (time, bond, site, xyz, m)
        rows = [(x[:, None] * dx).sum(3), dx[:, :, :, 2], dx[:, :, :, 0]]                 # purity, <Z>, <X>
        c, dc = p[:, self.double], d[:, :, self.double]
        purity, dpurity = (c ** 2).sum(2) / 4, (c[:, None] * dc).sum(3) / 2
        o, do = np.einsum("eu,tqum->tqem", self.offdiag, c), np.einsum("eu,tbqum->tbqem", self.offdiag, dc)
        size = np.abs(o)
        grow = np.where(size[:, None] > 1e-10, (o.conj()[:, None] * do).real / np.maximum(size[:, None], 1e-300), 0)
        rows.append((dpurity * 2 * size.sum(2)[:, None] + purity[:, None] * 2 * grow.sum(3)) / 3)        # CPsi
        return np.concatenate(rows, 2).transpose(3, 0, 2, 1).reshape(m, -1, n - 1)

    def capacity(self, starts):
        """Returns capacity, singular values, squared response by bond."""
        a = self.answers(starts)
        gram = np.einsum("mfb,mfc->mbc", a, a)
        square = np.maximum(np.linalg.eigvalsh(gram)[:, ::-1], 1e-300)
        return waterfill(square / NOISE ** 2, (self.n - 1) * SPREAD ** 2), np.sqrt(square), np.einsum("mbb->mb", gram)


def product(angles):
    """angles: (m, N, 2) with theta, phi of each qubit. Returns the expectation values of all strings, (4^N, m)."""
    th, ph = angles[..., 0], angles[..., 1]
    r = np.stack([np.ones_like(th), np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], 2)
    out = r[:, 0].T
    for q in range(1, r.shape[1]):
        out = (out[:, None] * r[:, q].T[None]).reshape(-1, len(r))
    return out


def pure(psi):
    """psi: (m, 2^N) amplitudes. Returns the expectation values of all strings, (4^N, m)."""
    m, n = len(psi), int(np.log2(psi.shape[1]))
    rho = (psi[:, :, None] * psi.conj()[:, None]).reshape([m] + [2] * (2 * n))
    rho = rho.transpose([0] + [a for q in range(n) for a in (1 + q, 1 + n + q)]).reshape([m] + [4] * n)
    turn = np.array([p.T.reshape(-1) for p in LETTERS])
    for q in range(n):
        rho = np.moveaxis(np.tensordot(turn, rho, (1, 1 + q)), 0, 1 + q)
    return rho.reshape(m, -1).real.T


def angles_of(kind, n, u):
    """u: (m, qubits drawn, 2) numbers in [0, 1)."""
    a = u * [np.pi, 2 * np.pi]
    if kind == "mirror":
        return np.concatenate([a, a[:, :n // 2][:, ::-1]], 1)
    if kind == "apart":
        return np.concatenate([a, a[:, :n // 2 - 1][:, ::-1]], 1)
    return a


def against_stored(channel):
    name = {5: "eq024_f71_optimality_svd.json", 6: "eq024_f71_optimality_n6.json"}[channel.n]
    stored = json.loads((RESULTS / name).read_text(encoding="utf-8"))
    seed, worst = stored["config"]["seed"], np.zeros(2)
    for kind, key, s in (("mirror", "f71_sym", seed), ("free", "f71_breaking", seed + 1)):
        sv, c = np.array([x["sv"] for x in stored[key]]), np.array([x["C"] for x in stored[key]])
        u = np.random.default_rng(s).random((len(sv), 3 if kind == "mirror" else channel.n, 2))
        bits, mine, _ = channel.capacity(product(angles_of(kind, channel.n, u)))
        worst = np.maximum(worst, [np.abs(mine - sv).max(), np.abs(bits - c).max()])
    print(f"  against {2 * len(sv)} stored starts of {name}: "
          f"singular values agree to {worst[0]:.0e}, bits to {worst[1]:.0e}")


def left_out(channel):
    """What the states of one and two qubits do not show: all their derivatives by the bonds at the six times are zero."""
    n, dim = channel.n, 4 ** channel.n
    answer = channel.maps[:, 1:].reshape(-1, dim)
    s = np.linalg.svd(answer, compute_uv=False)
    rank = int((s > 1e-9 * s[0]).sum())
    digit = (np.arange(dim)[:, None] >> (2 * np.arange(n))) & 3
    counts = np.stack([(digit == a).sum(1) for a in range(4)], 1) @ (n + 1) ** np.arange(4)
    same = (counts[:, None] == np.unique(counts)).astype(float)         # one column per sum of equal letter counts
    cells = np.ones((1, 1))                                             # one column per |x><y|, its digits 2 x + y
    for _ in range(n):
        cells = np.kron(cells, np.array([p.T.reshape(-1) for p in LETTERS]))
    far = cells[:, np.abs(np.array([0, -1, 1, 0])[digit].sum(1)) >= 3]  # x and y three or more excitations apart
    both = np.concatenate([same, far.real, far.imag], 1)
    print(f"  one and two qubits: answers of rank {rank} in {dim} dimensions "
          f"(singular values {s[rank - 1]:.0e} and {s[rank]:.0e} at the edge); "
          f"the {same.shape[1]} sums and the |x><y| three or more excitations apart answer with at most "
          f"{np.abs(answer @ both).max():.0e} and span {np.linalg.matrix_rank(both)}")


def sizes(which):
    for n in which:
        t0, channel = time.time(), Channel(n)
        print(f"N = {n}")
        if n in (5, 6):
            against_stored(channel)
        if n <= 5:
            left_out(channel)
        mean = {}
        for i, kind in enumerate(("mirror", "free", "apart")[:3 - n % 2]):
            drawn = {"mirror": (n + 1) // 2, "free": n, "apart": n // 2 + 1}[kind]
            u = np.random.default_rng([SEED, n, i]).random((DRAWS, drawn, 2))
            out = [channel.capacity(product(angles_of(kind, n, part))) for part in np.array_split(u, 4 if n < 6 else 40)]
            bits, sv, square = (np.concatenate(o) for o in zip(*out))
            even = 0.5 * (n - 1) * np.log2(1 + SPREAD ** 2 * (sv ** 2).mean(1) / NOISE ** 2)
            mean[kind] = bits.mean(), bits.std(ddof=1) / np.sqrt(DRAWS), even.mean()
            print(f"  {kind:6s}  mean {bits.mean():7.4f} +- {mean[kind][1]:.3f} bits (spread evenly {even.mean():6.3f}), "
                  f"median {np.median(bits):6.3f}, largest {bits.max():5.2f}; "
                  f"squared response {square.sum(1).mean():5.1f}, by bond {' '.join(f'{x:.1f}' for x in square.mean(0))}")
        for kind in ("mirror", "apart"):
            if kind in mean:
                (a, da, ea), (b, db, eb) = mean[kind], mean["free"]
                print(f"  {kind} - free: {a - b:+.3f} +- {np.hypot(da, db):.3f} bits; "
                      f"total {ea - eb:+.3f}, unevenness {a - b - ea + eb:+.3f}")
        if n == 4:
            quiet(channel)
        if n == 5:
            gain = np.array(LIGHT) ** 2 / NOISE ** 2
            five, four, small = (waterfill(gain[None, :k], k * s ** 2)[0]
                                 for k, s in ((5, SPREAD), (4, SPREAD), (5, SPREAD * GAMMA)))
            print(f"  the light in place of the bonds: {five:.2f} bits, its four strongest directions alone {four:.2f}; "
                  f"for changes of {100 * SPREAD:.0f} % of a rate in place of {100 * SPREAD / GAMMA:.0f} % {small:.2f}")
            evaluate(channel, "best of the sweep of April", {"angles": APRIL})
            for name, start in json.loads((RESULTS / "eq024_capacity_by_size.json").read_text(encoding="utf-8")).items():
                evaluate(channel, name, start)
        print(f"  ({time.time() - t0:.0f} s)", flush=True)


def evaluate(channel, name, start):
    if "angles" in start:
        a = np.array(start["angles"])
        r = product(a[None])
        psi = np.ones(1)
        for th, ph in a:
            psi = np.kron(psi, [np.cos(th / 2), np.exp(1j * ph) * np.sin(th / 2)])
    else:
        psi = np.array(start["re"]) + 1j * np.array(start["im"])
        psi = psi / np.linalg.norm(psi)
        r = pure(psi[None])
    bits, sv, _ = channel.capacity(r)
    part = (channel.answers(r)[0].reshape(N_TIMES, -1, 4) ** 2).sum((0, 2))
    part = 100 * np.array([part[:5].sum(), part[5:10].sum(), part[10:15].sum(), part[15:].sum()]) / part.sum()
    ones = np.array([bin(x).count("1") for x in range(32)])
    weight = [100 * (abs(psi[ones == k]) ** 2).sum() for k in range(6)]
    print(f"  start found, {name}: {bits[0]:.3f} bits, singular values {' '.join(f'{x:.2f}' for x in sv[0])}, "
          f"|psi - R psi| = {np.linalg.norm(psi - psi[mirror_index(5)]):.3f}, "
          f"0 to 5 excitations {' '.join(f'{x:.0f}' for x in weight)} %; "
          f"of the squared response {part[0]:.0f} % in the purities, {part[1]:.0f} % in <Z>, {part[2]:.0f} % in <X>, "
          f"{part[3]:.0f} % in CPsi")


def quiet(channel):
    """A start orthogonal to every Dicke state that hardly answers, with the light and without."""
    up, down = np.array([1, 1]) / 2 ** 0.5, np.array([1, -1]) / 2 ** 0.5
    kets = [np.kron(np.kron(a, b), np.kron(b, a)) for a, b in ((up, down), (down, up))]
    psi = (kets[0] - kets[1]) / 2 ** 0.5
    ones = np.array([bin(x).count("1") for x in range(16)])
    dicke = sum(psi[ones == k].sum() ** 2 / (ones == k).sum() for k in range(5))
    for c, light in ((channel, GAMMA), (Channel(4, 0.0), 0.0)):
        bits, sv, _ = c.capacity(pure(psi[None]))
        print(f"  (|+--+> - |-++->)/sqrt 2, weight on the Dicke states {dicke:.0e}, light {light}: "
              f"{bits[0]:.3f} bits, largest singular value {sv[0, 0]:.0e}")


def mirror_index(n):
    return np.array([int(format(k, f"0{n}b")[::-1], 2) for k in range(2 ** n)])


def climb(out, climbs=(40, 40, 24, 24)):
    from scipy.optimize import minimize
    channel, rev, rng = Channel(5), mirror_index(5), np.random.default_rng(SEED)

    def amplitudes(x):
        v = x[:, :32] + 1j * x[:, 32:]
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    def symmetric(x):
        v = amplitudes(x)
        v = v + v[:, rev]
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    whole = lambda x: x.reshape(len(x), -1, 2)
    folded = lambda x: np.concatenate([whole(x), whole(x)[:, :2][:, ::-1]], 1)
    families = {"F71-symmetric product": (6, lambda x: product(folded(x))), "product": (10, lambda x: product(whole(x))),
                "F71-symmetric": (64, lambda x: pure(symmetric(x))), "any pure start": (64, lambda x: pure(amplitudes(x)))}
    found = {}
    for (name, (dim, build)), tries in zip(families.items(), climbs):
        shift = 1e-5 * np.vstack([np.zeros(dim), np.eye(dim), -np.eye(dim)])

        def value_and_slope(x):
            c = channel.capacity(build(x + shift))[0]
            return -c[0], -(c[1:dim + 1] - c[dim + 1:]) / 2e-5

        runs = []
        for _ in range(tries):
            x0 = rng.random(dim) * 2 * np.pi if dim < 64 else rng.standard_normal(dim)
            runs.append(minimize(value_and_slope, x0, jac=True, method="L-BFGS-B", options={"maxiter": 400}))
        runs.sort(key=lambda r: r.fun)
        print(f"{name}: {tries} climbs, best four {' '.join(f'{-r.fun:.3f}' for r in runs[:4])} bits", flush=True)
        x = runs[0].x[None]
        if dim < 64:
            a = (folded(x) if dim == 6 else whole(x))[0]
            a = np.where(np.sin(a[:, :1]) < 0, a * [-1, 1] + [2 * np.pi, np.pi], a) % (2 * np.pi)     # theta in [0, pi]
            found[name] = {"angles": a.round(4).tolist()}
        else:
            psi = (symmetric(x) if name == "F71-symmetric" else amplitudes(x))[0]
            psi = psi * np.exp(-1j * np.angle(psi[np.argmax(np.abs(psi))]))
            found[name] = {"re": psi.real.round(4).tolist(), "im": psi.imag.round(4).tolist()}
        evaluate(channel, name, found[name])
    Path(out).write_text(json.dumps(found, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if sys.argv[1:2] == ["climb"]:
        climb(sys.argv[2])
    else:
        sizes([int(c) for c in (sys.argv[1] if len(sys.argv) > 1 else "3456")])
