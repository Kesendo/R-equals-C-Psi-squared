"""
The heartbeat's crossings of CΨ = 1/4, counted until no finer reading changes them
==================================================================================

The stored heartbeat runs (C#, `resonance N rates --j J --bell`) step with RK4 at 0.01 and read CΨ(0,1) every 0.05. A swing
that goes through 1/4 and comes back between two readings is not seen there. This script counts the same runs twice, as that
reading sees them and as they are:

  1. the rows our pages quote, from experiments/crossing/TEMPORAL_SACRIFICE.md, simulations/results/bridge_lifecycle.txt and
     resonance_optimization.txt, and every row of bridge_bandwidth.txt: the stored number reproduced, then the number on finer
     readings; and the edge-lit N = 7 chain with bonds stronger than any stored row has;
  2. the N = 3 pair beside a darker and darker third site, followed until it cannot come up to 1/4 any more, and the same
     pair without any light;
  3. the N = 7 chain in very little light: when its pair first comes down to 1/4;
  4. the mutual information of the N = 3 pair: its beat, and what it keeps at the end;
  5. the pair alone, with its one bond, from the Bell state, from |++> and from |01>;
  6. how far the N = 3 pair swings, early and late;
  7. what the pair's two Z readings have in common along the beat.

The setting is the runs' own: a Heisenberg chain H = J Σ (XX + YY + ZZ), Z light at rate γ_k on site k (the coherence |x><y| fades
at 2 Σ γ_k over the sites where x and y differ), the start Bell(0,1) x |+>^(N-2), and CΨ = Tr ρ² · L₁ / 3 of the pair (0,1).

How it counts. The generator is linear and constant, so every element of the pair's state is a sum of B exp(w t) over the
modes of the whole chain, exact at every t. H keeps the number of ones on each side, so the modes come block by block, one block
for each pair of numbers (m, n), and the pair sees only the blocks with |m - n| <= 2. One RK4 step multiplies a mode by
1 + z + z²/2 + z³/6 + z⁴/24, z = w · 0.01, so the stored run is the same sum with that factor in the place of exp(z).

Where the exact sum turns round near 1/4, the place is read again finer and finer, until the turn stands clear of 1/4 by more
than the grain of the reading. "Settled" is the count after that: it must come out the same from half the step, and no turn may
come so close to 1/4 that the rounding could decide it.

"Followed to the end": |every element| <= Σ |B| exp(Re w · t), and that bound can only fall. Once CΨ formed from the bounds is
below 1/4, no later crossing exists.

Output: simulations/results/heartbeat_crossing_counts.txt  (four rows at a time; a few minutes)
"""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "heartbeat_crossing_counts.txt"
LINES = []


def log(s=""):
    print(s, flush=True)
    LINES.append(s)


# ---------------------------------------------------------------- the chain, its light and its modes
PAULIS = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex))
TURNED = [4 * (3 - b) + 3 - a for a in range(4) for b in range(4)]      # the pair's element (a, b): every bit turned over, mirrored


def site(p, k, N):
    return np.kron(np.kron(np.eye(2 ** k), p), np.eye(2 ** (N - 1 - k)))


BELL, PLUS, ZERO_ONE = np.array([1, 0, 0, 1]) / np.sqrt(2), np.ones(4) / 2, np.array([0., 1, 0, 0])


def modes(N, J, light, pair=BELL):
    """The pair's state as B exp(w t): B is 16 x K, w the K eigenvalues that the start reaches and the pair sees; and the
    largest residual of the solver. The start is `pair` x |+>^(N-2). For N > 2 it must stay itself when every bit is turned
    over, as the Bell state does: half of the blocks are read off the other half that way."""
    d, e = 2 ** N, 2 ** (N - 2)
    H = J * sum(site(p, k, N) @ site(p, k + 1, N) for k in range(N - 1) for p in PAULIS)
    i = np.arange(d)
    fade = np.zeros((d, d))
    for k, g in enumerate(light):
        bit = (i >> (N - 1 - k)) & 1
        fade -= 2 * g * (bit[:, None] != bit[None, :])
    psi = np.kron(pair, np.ones(e) / np.sqrt(e))
    rho = np.outer(psi, psi).astype(complex)
    ones = np.array([bin(x).count("1") for x in range(d)])
    B, W, worst = [], [], 0.0
    for n in range(N + 1):
        for m in range(n, min(N - n, n + 2) + 1):      # m < n mirrors m > n; m + n > N is m + n < N with every bit turned over
            x, y = i[ones == m], i[ones == n]
            L = (-1j * (np.kron(H[np.ix_(x, x)], np.eye(len(y))) - np.kron(np.eye(len(x)), H[np.ix_(y, y)].T))
                 + np.diag(fade[np.ix_(x, y)].ravel()))
            w, V = np.linalg.eig(L)
            start = rho[np.ix_(x, y)].ravel()
            c = np.linalg.solve(V, start)
            worst = max(worst, np.abs(V @ c - start).max(), np.abs(L @ V - V * w).max())
            x, y = np.repeat(x, len(y)), np.tile(y, len(x))
            same = np.nonzero(x % e == y % e)[0]        # the other sites agree: these entries reach the pair
            P = np.zeros((16, len(x)))
            P[4 * (x[same] // e) + y[same] // e, same] = 1
            part = (P @ V) * c
            keep = np.abs(part).max(0) > 1e-14
            part, w = part[:, keep], w[keep]
            B.append(part)
            W.append(w)
            if m + n < N:
                B.append(part[TURNED].conj())
                W.append(w.conj())
    return np.hstack(B), np.concatenate(W), worst


def cpsi(size):
    """CΨ from the sizes |ρ_ab| of the pair's elements (..., 4, 4)."""
    size = np.maximum(size, np.swapaxes(size, -1, -2))
    return (size ** 2).sum((-2, -1)) * (size.sum((-2, -1)) - np.einsum("...ii->...", size)) / 3


def read(B, w, base, offsets):
    """CΨ at every base + offset, exact."""
    table = np.exp(np.outer(w, offsets))
    return np.array([cpsi(np.abs((B * np.exp(w * b)) @ table).T.reshape(-1, 4, 4)) for b in base])


def grid(B, w, T, h, block=500):
    """CΨ at 0, h, 2h, ... T, exact."""
    n = int(round(T / h)) + 1
    return read(B, w, np.arange(0, n, block) * h, np.arange(block) * h).ravel()[:n]


def as_stored(B, w, T, h=0.01, every=5):
    """CΨ as the stored runs hold it: RK4 at step h, read at every fifth step."""
    z = w * h
    step = 1 + z + z ** 2 / 2 + z ** 3 / 6 + z ** 4 / 24
    n = np.arange(0, int(round(T / h)) + 1, every)
    return cpsi(np.abs(B @ step[:, None] ** n[None, :]).T.reshape(-1, 4, 4))


# ---------------------------------------------------------------- counting
def crossings(v):
    """The places k where the readings v pass 1/4 between k - 1 and k, and how many of them go down."""
    above = v >= 0.25
    at = np.nonzero(above[1:] != above[:-1])[0] + 1
    return at, int(above[at - 1].sum())


def settle(B, w, v, h):
    """The count from the readings v at step h, with every turn near 1/4 read again finer and finer until it stands clear of
    1/4 by more than the grain of the reading: down, up, first time, last time, and how close to 1/4 a turn comes."""
    t, mid = np.arange(len(v)) * h, v[1:-1]
    left, right, off = mid - v[:-2], mid - v[2:], np.abs(mid - 0.25)
    turn = left * right >= 0
    near = turn & (off < 2 * np.maximum(np.abs(left), np.abs(right)))
    close = off[turn & ~near].min(initial=np.inf)
    k = np.nonzero(near)[0]
    centre, dip, width, ts, vs = t[k + 1], left[k] <= 0, h, [t], [v]
    while len(centre):
        if width < 1e-9:
            raise RuntimeError(f"a turn touches 1/4 at t = {centre[0]}")
        fine = np.linspace(-width, width, 401)
        again = read(B, w, centre, fine)
        ts.append((centre[:, None] + fine).ravel())
        vs.append(again.ravel())
        row, j = np.arange(len(centre)), np.where(dip, again.argmin(1), again.argmax(1)).clip(1, 399)
        off = np.abs(again[row, j] - 0.25)
        grain = np.maximum(np.abs(again[row, j] - again[row, j - 1]), np.abs(again[row, j] - again[row, j + 1]))
        close = min(close, off[off > grain].min(initial=np.inf))
        centre, dip, width = (centre + fine[j])[off <= grain], dip[off <= grain], width / 100
    t, v = np.concatenate(ts), np.concatenate(vs)
    order = np.argsort(t, kind="stable")
    t, v = t[order], v[order]
    at, down = crossings(v)
    return down, len(at) - down, t[at[0]] if len(at) else None, t[at[-1]] if len(at) else None, close


def twice(B, w, T, worst, h=0.001):
    """The settled count, taken at h and at h/2; the two must agree, and the rounding must not reach the closest turn."""
    v = grid(B, w, T, h / 2)
    one, two = settle(B, w, v[::2], h), settle(B, w, v, h / 2)
    if one[:2] != two[:2]:
        raise RuntimeError(f"the count has not settled: {one[:2]} at step {h}, {two[:2]} at half of it")
    if two[4] < 100 * worst:
        raise RuntimeError(f"a turn comes to {two[4]:.1e} of 1/4 and the solver is good to {worst:.1e}")
    return two, v


# ---------------------------------------------------------------- the rows
QUIET, QUIETER, EDGE = (1e-4, 1e-4, 0.01), (1e-4, 1e-4, 0.005), (0.344,) + (0.001,) * 6
STORED = [                                              # (N, light, J, up to, the count as printed, None where none is)
    [(3, QUIET, 2, 20, 47), (3, QUIET, 5, 20, 81), (3, QUIET, 5, 30, 107), (3, QUIETER, 5, 30, 137), (3, QUIETER, 5, 60, 227)],
    [(3, (1e-4, 1e-4, g), 5, 30, q) for g, q in
     ((0.001, 48), (0.002, 107), (0.003, 139), (0.004, 137), (0.006, 131), (0.007, 131), (0.008, 133), (0.02, 59), (0.05, 21),
      (0.1, 11), (0.2, 7), (0.5, 1))],
    [(3, (0.05,) * 3, J, 20, q) for J, q in
     ((0.5, 1), (1, 1), (2, 3), (3, 7), (5, 7), (7, 11), (10, 9), (12, 9), (15, 5), (20, 9))],
    [(5, (0.05,) * 5, J, 20, q) for J, q in
     ((0.5, 1), (1, 3), (2, 1), (3, 1), (5, 5), (7, 5), (10, 7), (12, 13), (15, 15), (20, 19))],
    [(7, EDGE, J, 20, q) for J, q in
     ((0.5, 1), (1, 1), (1.5, 3), (1.7, 5), (1.8, 5), (1.9, 5), (2, 7), (2.1, 5), (2.2, 5), (2.3, 5), (2.5, 5), (2.7, 5), (3, 1),
      (3.5, 1), (4, 1), (5, 1), (6, 1), (7, 5), (8, 5), (9, 7), (10, 9), (12, 11), (15, 9))],
    [(7, (0.05,) * 7, 1, 20, 3)] + [(7, (edge,) + (each,) * 6, J, 20, q) for J, edge, each, q in
     ((2, 0.05, 0.05, 1), (2, 0.11, 0.04, 1), (2, 0.17, 0.03, 3), (2, 0.23, 0.02, 7), (2, 0.29, 0.01, 7), (2, 0.32, 0.005, 7),
      (2, 0.3494, 0.0001, 7), (12, 0.05, 0.05, 11), (12, 0.11, 0.04, None), (12, 0.17, 0.03, None), (12, 0.23, 0.02, 11),
      (12, 0.29, 0.01, 11), (12, 0.32, 0.005, 11), (12, 0.3494, 0.0001, 11))]]
STRONGER = (20, 30, 50, 100)
DARKER = (0.05, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001, 0.0005)


def stored_row(row):
    N, light, J, T, stored = row
    B, w, worst = modes(N, J, light)
    again = len(crossings(as_stored(B, w, T))[0])
    if stored not in (None, again):
        raise RuntimeError(f"stored {stored}, reproduced {again}: N = {N}, J = {J}, light {light}")
    (down, up, _, last, close), v = twice(B, w, T, worst)
    on = [len(crossings(v[::every])[0]) for every in (100, 20, 2)]
    name = (f"{light[0]:g} on each" if len(set(light)) == 1 else
            " ".join(f"{g:g}" for g in light) if N < 7 else f"{light[0]:g}, then {light[1]:g} on each")
    return (f"   {N}   {name:<27} {J:>4}   {T:>5}   {stored or '-':>6}   {on[0]:>5} {on[1]:>6} {on[2]:>6}   {down + up:>7}"
            f"   {f'{down} + {up}':>9}   {last:>9.2f}"), close, worst


def stronger_row(J):
    """The edge-lit N = 7 chain with bonds stronger than in any stored row: the settled count up to t = 20."""
    B, w, worst = modes(7, J, EDGE)
    down, up, _, last, close = twice(B, w, 20, worst, h=0.02 / J)[0]
    return f"   {J:>4}   {down + up:>7}   {f'{down} + {up}':>9}   {last:>9.2f}", close, worst


def the_end(B, w, T):
    """A whole number from T on where the bound on CΨ is below 1/4: no crossing comes after it."""
    size = np.abs(B)
    while cpsi((size * np.exp(np.minimum(w.real, 0) * T)).sum(1).reshape(4, 4)) >= 0.25:
        T = np.ceil(1.05 * T)
    return T


def darker_row(g):
    B, w, worst = modes(3, 5, (1e-4, 1e-4, g))
    T = the_end(B, w, 30.0)
    early = twice(B, w, 30, worst)[0]
    down, up, first, last, close = twice(B, w, T, worst)[0]
    return early[0] + early[1], down, up, first, last, T, close, worst


def no_light():
    """The N = 3 pair with no light on any site: the lowest and the highest CΨ in the time pi/J after which it is back."""
    B, w, worst = modes(3, 5, (0.0, 0.0, 0.0))
    v = read(B, w, [0.0], np.linspace(0, np.pi / 5, 20001))[0]
    if worst > 1e-10 or abs(v[-1] - v[0]) > 1e-10:
        raise RuntimeError(f"without light the pair is not back at pi/J: {v[0]} and {v[-1]}, residual {worst:.1e}")
    return v.min(), v.max()


def lone_pair(J):
    """The whole count of the pair alone, light 0.05 on both sites, from the Bell state, from |++> and from |01>."""
    row = []
    for start in (BELL, PLUS, ZERO_ONE):
        B, w, worst = modes(2, J, (0.05, 0.05), start)
        down, up, _, last, _ = twice(B, w, the_end(B, w, 1.0), worst)[0]
        row.append((down, up, last))
    return row


def moved(J, start):
    """How far the bond takes the pair alone from what the light by itself makes of it: the largest element of the difference,
    up to t = 5."""
    t = np.linspace(0, 5, 501)
    one, two = ((B @ np.exp(np.outer(w, t))) for B, w, _ in (modes(2, j, (0.05, 0.05), start) for j in (J, 0)))
    return np.abs(one - two).max()


def mutual(B, w, t):
    """The mutual information of the two sites, in bits, at the times t."""
    R = (B @ np.exp(np.outer(w, t))).T.reshape(-1, 4, 4)
    Q = R.conj().swapaxes(1, 2)                         # B holds one of each mirrored pair of blocks
    R = np.where(np.abs(R) >= np.abs(Q), R, Q)

    def entropy(rho):
        p = np.clip(np.linalg.eigvalsh(rho), 1e-300, None)
        return -(p * np.log2(p)).sum(-1)

    cut = R.reshape(-1, 2, 2, 2, 2)
    return entropy(np.einsum("tijkj->tik", cut)) + entropy(np.einsum("tijil->tjl", cut)) - entropy(R)


def low_light():
    B, w, worst = modes(7, 2, (0.01,) + (1e-4,) * 6)
    found, v = twice(B, w, 40, worst)
    v = v[:40001]                                       # step 0.0005: these readings end at t = 20
    return v.min(), v.max(), found[2]


def main():
    log("THE HEARTBEAT'S CROSSINGS OF CΨ = 1/4, COUNTED UNTIL NO FINER READING CHANGES THEM")
    log("written by simulations/crossing/heartbeat_crossing_counts.py")
    log()
    closest, worst = np.inf, 0.0
    with ProcessPoolExecutor(max_workers=4) as pool:
        low = pool.submit(low_light)                    # the long chains go first
        stored = [pool.map(stored_row, group) for group in reversed(STORED)][::-1]
        stronger = pool.map(stronger_row, STRONGER)
        darker = pool.map(darker_row, DARKER)
        log("1. THE STORED ROWS")
        log("   stored: as printed in the source, and reproduced here (RK4 at 0.01, read every 0.05); -: not run there")
        log("   0.05, 0.01, 0.001: the exact sum, read at this step; settled: the count no finer reading changes")
        log()
        log("   N   light on the sites            J   up to   stored    0.05   0.01  0.001   settled   down + up   last at t")
        for group in stored:
            for text, close, off in group:
                log(text)
                closest, worst = min(closest, close), max(worst, off)
            log()
        log("   The N = 7 chain with 0.344 on the first site and 0.001 on each of the others, bonds stronger than in any stored row, up")
        log("   to t = 20. Only the ratio of the bonds to the light enters the whole count: stronger bonds are less light.")
        log("      J   settled   down + up   last at t")
        for text, close, off in stronger:
            log(text)
            closest, worst = min(closest, close), max(worst, off)
        log()
        log("2. THE N = 3 PAIR BESIDE A DARKER AND DARKER THIRD SITE  (J = 5, light 0.0001 on each site of the pair)")
        log("   from the time T on, the bound keeps CΨ below 1/4: the count is the whole count")
        log("   dose: the sum of the three rates times the time")
        log()
        log("   light on the third site   by t = 30   whole count     down + up   first at t    dose   last at t    dose       T")
        early, whole = [], []
        for g, (at30, down, up, first, last, T, close, off) in zip(DARKER, darker):
            early.append(at30)
            whole.append(down + up)
            log(f"   {g:<23g}   {at30:>9}   {down + up:>11}   {f'{down} + {up}':>11}   {first:>10.2f}   {(g + 2e-4) * first:.3f}"
                f"   {last:>9.2f}   {(g + 2e-4) * last:.3f}   {T:>5.0f}")
            closest, worst = min(closest, close), max(worst, off)
        if early.index(max(early)) in (0, len(early) - 1):
            raise RuntimeError("by t = 30 the largest count sits at an end of the row")
        if any(b <= a for a, b in zip(whole, whole[1:])):
            raise RuntimeError("the whole count does not grow as the third site gets darker")
        log()
        log("   By t = 30 the largest count sits inside the row. The whole count grows from each row to the next:")
        log("   in these rows, the darker the third site, the more crossings.")
        log()
        least, most = no_light()
        if least <= 0.25:
            raise RuntimeError("without light the pair comes down to 1/4 by itself")
        log(f"   Without light on any site the pair is back every π/J = {np.pi / 5:.3f} and CΨ stays between {least:.4f} and {most:.4f}, above 1/4")
        log("   all the time. The light lowers the swing with the dose: the crossings begin when its low end comes below 1/4 and end")
        log("   when its high end does. The darker the third site, the longer the time between the two, at the same beat.")
        log()
        log(f"   Closest any turn of parts 1 and 2 comes to 1/4: {closest:.0e}. Largest residual of the solver: {worst:.1e}.")
        log()
        log("3. THE N = 7 CHAIN IN VERY LITTLE LIGHT  (0.01 on the first site, 0.0001 on each of the others, J = 2)")
        least, most, first = low.result()
        if least < 0.25:
            raise RuntimeError("the pair is already below 1/4 by t = 20")
        log(f"   up to t = 20 CΨ stays between {least:.4f} and {most:.4f}; first below 1/4 at t = {first:.2f}")
        log()
    log("4. THE MUTUAL INFORMATION OF THE N = 3 PAIR, AND WHAT IT KEEPS")
    log("   Bond and light leave the weight of each number of ones as it is, a quarter each for 0, 1, 2, 3 in this start, and")
    log("   mix everything within one number. The pair ends diagonal with weights 1/3, 1/6, 1/6, 1/3 on 00, 01, 10, 11.")
    p = np.array([1 / 3, 1 / 6, 1 / 6, 1 / 3])
    B, w, _ = modes(3, 5, QUIETER)
    if np.abs(B[:, np.abs(w) < 1e-9].sum(1).reshape(4, 4) - np.diag(p)).max() > 1e-10:
        raise RuntimeError("the end state is not the one named here")
    t = np.arange(0, 64, 0.001)
    mi = mutual(B, w, t)
    top = np.nonzero((mi[1:-1] > mi[:-2]) & (mi[1:-1] >= mi[2:]))[0] + 1
    high = np.nonzero((mi[top[1:-1]] > mi[top[:-2]]) & (mi[top[1:-1]] > mi[top[2:]]))[0] + 1
    low = np.setdiff1d(np.arange(len(top)), high)
    apart = np.diff(t[top[high]])
    between = {np.count_nonzero((low > a) & (low < b)) for a, b in zip(high, high[1:])}
    if len(between) != 1:
        raise RuntimeError("not every two high peaks have the same number of low ones between them")
    log("   The mutual information of that pair beside a third site at 0.005 (J = 5), up to t = 64, past the last crossing:")
    log(f"   {len(high)} high peaks, {apart.min():.3f} to {apart.max():.3f} apart, from {mi[top[high[0]]]:.2f} at t = {t[top[high[0]]]:.2f}"
        f" to {mi[top[high[-1]]]:.2f} at t = {t[top[high[-1]]]:.2f}.")
    log(f"   Between each two of them {between.pop()} low ones, from {mi[top[low]].max():.2f} to {mi[top[low]].min():.2f}.")
    kept = 2 + (p * np.log2(p)).sum()
    log(f"   At the end it is 2 - {2 - kept:.4f} = {kept:.4f} bits, of 2 at the start.")
    log()
    log("5. THE PAIR ALONE  (N = 2, light 0.05 on both sites, followed to the end)")
    log("     J   from the Bell state       at t   from |++>       at t   from |01>   down + up   last at t")
    for J in (0.5, 1, 2, 5, 10, 20):
        (d, u, t), (e, v, s), (down, up, last) = lone_pair(J)
        if max(moved(J, BELL), moved(J, PLUS)) > 1e-12 or moved(J, ZERO_ONE) < 0.1:
            raise RuntimeError("the bond moves the Bell state or |++>, or it does not move |01>")
        log(f"   {J:>3}   {d + u:>19}   {t:>8.2f}   {e + v:>9}   {s:>8.2f}   {down + up:>9}   {f'{down} + {up}':>9}   {last:>9.2f}")
    log("   The bond leaves the Bell state and |++> as they are, so only the light changes them. |01> is carried to |10> and back.")
    log()
    log("6. HOW FAR THE N = 3 PAIR SWINGS  (J = 5, light 0.0001 on each site of the pair, 0.01 on the third)")
    log("   the lowest and the highest CΨ in windows one time unit long, exact, read every 0.0005; its last crossing is at t = 25.81")
    log("     t from   to     lowest   highest   between them")
    B, w, _ = modes(3, 5, QUIET)
    v = grid(B, w, 41, 0.0005)
    swing = []
    for a in (2, 7, 14, 19, 26, 40):
        part = v[a * 2000:(a + 1) * 2000 + 1]
        swing.append((part.min(), part.max()))
        log(f"   {a:>8}   {a + 1:>2}   {part.min():>8.3f}   {part.max():>7.3f}   {part.max() - part.min():>12.3f}")
    if any(b[0] >= a[0] or b[1] >= a[1] or b[1] - b[0] >= a[1] - a[0] for a, b in zip(swing, swing[1:])):
        raise RuntimeError("the swing does not both sink and narrow from window to window")
    log("   Both ends sink and the swing narrows. The crossings end when its top stays below 1/4; the pair is still swinging then.")
    log()
    log("7. WHAT THE PAIR'S TWO Z READINGS HAVE IN COMMON  (the pair of part 6, up to t = 20)")
    t = np.arange(40001) * 0.0005
    P = (B[[0, 5, 10, 15]] @ np.exp(np.outer(w, t))).real.clip(1e-300)           # the weights on 00, 01, 10, 11
    a, b = P[0] + P[1], P[0] + P[2]
    both = sum(-(x * np.log2(x) + (1 - x) * np.log2(1 - x)) for x in (a, b)) + (P * np.log2(P)).sum(0)
    if np.abs(P.sum(0) - 1).max() > 1e-10:
        raise RuntimeError("the four weights do not add up to one")
    at, _ = crossings(v[:40001])
    low = np.count_nonzero((both[1:] < 0.05) & (both[:-1] >= 0.05))
    log(f"   Their mutual information, in bits, runs between {both.min():.3f} and {both.max():.3f} and falls below 0.05 {low} times.")
    log(f"   At the {len(at)} crossings of 1/4 it is anything from {both[at].min():.3f} to {both[at].max():.3f}.")
    log("   Once the bond to the third site is cut, <ZZ> stays where it is: the pair's own bond commutes with ZZ, and so does the light.")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    t0 = time.time()
    main()
    OUT.write_text("\n".join(LINES) + "\n", encoding="utf-8", newline="\n")
    print(f"\n[{time.time() - t0:.0f} s]")
