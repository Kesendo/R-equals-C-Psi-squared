#!/usr/bin/env python3
"""One excitation, the slow mode and the level 1/4 (experiments/crossing/CUSP_LENS_CONNECTION.md).

Heisenberg chain H = J sum (XX + YY + ZZ), J = 1, Z-dephasing with the rates of
simulations/boundary_straddling_sweep_v2.py. CPsi of a pair is Tr(rho_pair^2) * L1 / 3.

  1  how much one excitation on site k overlaps the slow mode, for every site, N = 5, 6, 7;
     the stored sweep must come out of it as (one-excitation share of the state) x (site value) x
     (one factor per N). The factor is there because the sweep divides by the best state at one phase
     of the slow mode, and here the best is taken over all phases
  2  single excitations that cross 1/4, inside the one-excitation block and, at N = 5, once more
     with the full 32 x 32 density matrix
  3  the purity a state ends with, sum over w of p_w^2 / C(N, w), in fractions, and the state itself
     reached by evolution
  4  when each pair of Bell+center crosses 1/4, and how fast its mean does
  5  the slowest mode between the sectors 0 and 1 beside the slowest inside sector 1, and who reaches it
  6  the retracted first sweep against the second: one factor per N

The fractions of section 3 are exact. The rest is in floats; the numbers the page prints are held
against its rounding, and the largest deviation is printed beside the other checks.
"""
import json
import os
import sys
from fractions import Fraction as F
from math import comb

import numpy as np
from scipy.linalg import eig, expm

sys.stdout.reconfigure(encoding="utf-8")
HERE = os.path.dirname(os.path.abspath(__file__))
SWEEP = os.path.join(HERE, "..", "results", "boundary_straddling_v2", "sweep_results.json")
SWEEP_1 = os.path.join(HERE, "..", "results", "boundary_straddling", "sweep_results.json")
FAILED = []


def check(name, ok, note=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {name}" + (f"   [{note}]" if note else ""))
    if not ok:
        FAILED.append(name)


def on_page(name, value, text):
    """The value, rounded as the page prints it, must be the page's text."""
    digits = len(text.split(".")[1])
    check(f"{name}: {text}", f"{value:.{digits}f}" == text, f"{value:.6f}")


def rates(N):
    if N == 5:
        g = 1 / (2 * np.array([5.22, 122.70, 243.85, 169.97, 237.57]))
        return g / g.min() * 0.05
    return np.concatenate([[2.336], np.linspace(0.050, 0.099, N - 1)])


def block_generator(N):
    """The generator on the N x N block of one excitation, row-stacked."""
    g, h = rates(N), np.zeros((N, N))
    for b in range(N - 1):
        h[b, b + 1] = h[b + 1, b] = 2.0
    for k in range(N):
        h[k, k] = (N - 1) - 2 * ((k > 0) + (k < N - 1))
    light = [0 if a == b else -2 * (g[a] + g[b]) for a in range(N) for b in range(N)]
    one = np.eye(N)
    return -1j * (np.kron(h, one) - np.kron(one, h.T)) + np.diag(light)


def slowest_left(M):
    w, left = eig(M, left=True, right=False)
    k = max((k for k in range(len(w)) if abs(w[k].real) > 1e-9), key=lambda k: w[k].real)
    return w[k], left[:, k]


def slow_functional(N):
    """A with c_slow(rho) = sum_ab A_ab rho_ab, scaled so that the best pure state reads 1."""
    lam, v = slowest_left(block_generator(N))
    A = v.conj().reshape(N, N)
    A = A * np.exp(-1j * np.angle(A[N - 1, N - 1]))       # the free phase: last diagonal entry positive
    best = 0.0
    for p in np.linspace(0, np.pi, 2881):
        ev = np.linalg.eigvalsh((np.exp(1j * p) * A.T + np.exp(-1j * p) * A.conj()) / 2)
        best = max(best, ev[-1], -ev[0])
    return lam, A / best


def pair_cpsi(r, i, j):
    """CPsi of the pair (i, j) from the one-excitation block r."""
    a, b, c = r[i, i].real, r[j, j].real, abs(r[i, j])
    return ((1 - a - b) ** 2 + a * a + b * b + 2 * c * c) * 2 * c / 3


print("1. One excitation on site k against the slow mode (best pure one-excitation state = 1)")
SLOW = {}
stored = json.load(open(SWEEP, encoding="utf-8"))["results"]
for N in (5, 6, 7):
    lam, A = slow_functional(N)
    SLOW[N] = A
    site = np.abs(np.diag(A))
    print(f"  N = {N}, slowest rate {lam.real:.4f}, per site:", " ".join(f"{x:.3f}" for x in site))
    check(f"N = {N}: the diagonal sums to zero", abs(np.trace(A)) < 1e-10, f"{abs(np.trace(A)):.0e}")
    mine = [r for r in stored if r["N"] == N]

    def misfit(values):
        """Largest difference to the sweep, with the one factor fixed on its largest entry."""
        def share(r):                             # family C: cos(t)|00> + sin(t)|11>, the angle in the label
            return np.cos(np.pi / int(r["label"].split("pi/")[1].split(")")[0].split("+")[0])) ** 2 if r["family"] == "C" else 0.5
        top = max(mine, key=lambda r: r["c_slow_normalized"])
        f = top["c_slow_normalized"] / (share(top) * values[top["exc_site"]])
        return f, max(abs(f * share(r) * values[r["exc_site"]] - r["c_slow_normalized"]) for r in mine)

    f, off = misfit(site)
    check(f"N = {N}: the sweep's {len(mine)} candidates are share x site value x {f:.4f}",
          off < 2e-6 and 1 <= f < 1.002, f"largest difference {off:.0e}")
    check(f"N = {N}, control: with the chain read backwards they are not", misfit(site[::-1])[1] > 0.01,
          f"{misfit(site[::-1])[1]:.3f}")
TABLE = {5: "0.201 0.182 0.048 0.149 0.282", 6: "0.028 0.137 0.363 0.520 0.466 0.187",
         7: "0.017 0.087 0.246 0.398 0.452 0.359 0.136"}
for N in TABLE:
    check(f"N = {N}: the page's row", " ".join(f"{x:.3f}" for x in np.abs(np.diag(SLOW[N]))) == TABLE[N])
d5 = np.diag(SLOW[5]).real
check("N = 5: the diagonal is real", np.abs(np.diag(SLOW[5]).imag).max() < 1e-9, f"{np.abs(np.diag(SLOW[5]).imag).max():.0e}")
print("  N = 5 with signs:", " ".join(f"{x:+.3f}" for x in d5), "  rates:", " ".join(f"{x:.3f}" for x in rates(5)))
check("N = 5: the quietest site overlaps least", np.argmin(np.abs(d5)) == np.argmin(rates(5)))
on_page("the lowest start among the candidates", min(r["cpsi0_max"] for r in stored), "0.289")
print("  sites the sweep tried:", {N: sorted({r["exc_site"] for r in stored if r["N"] == N}) for N in (5, 6, 7)})

print("\n2. Single excitations that cross 1/4 (largest CPsi over neighbouring pairs)")
DT = 0.001


def follow(N, psi, steps=2000):
    U, r = expm(block_generator(N) * DT), np.outer(psi, np.conj(psi)).astype(complex).reshape(-1)
    out = []
    for _ in range(steps + 1):
        m = r.reshape(N, N)
        out.append([pair_cpsi(m, i, i + 1) for i in range(N - 1)])
        r = U @ r
    return np.array(out)


for N in (5, 6, 7):
    one = np.eye(N)
    for name, psi in (("the last site", one[N - 1]), ("the last two sites, equally", (one[N - 2] + one[N - 1]) / 2 ** 0.5)):
        c = follow(N, psi)
        k, p = np.unravel_index(c.argmax(), c.shape)
        ov = abs((SLOW[N] * np.outer(psi, psi)).sum())
        above = c.max(axis=1) > 0.25
        print(f"  N = {N}, {name}: overlap {ov:.3f}, starts at {c[0].max():.4f}, "
              f"largest {c.max():.4f} on ({p},{p + 1}) at t = {k * DT:.3f}, passes 1/4 {int(np.sum(above[1:] != above[:-1]))} time(s)")
        check("it crosses 1/4 and overlaps the slow mode by 0.10 or more", above.any() and not above[-1] and ov >= 0.10)
        if name == "the last site":
            on_page("its largest CPsi", c.max(), {5: "0.261", 6: "0.253", 7: "0.253"}[N])
        if N == 5:
            on_page("its overlap", ov, "0.282" if name == "the last site" else "0.680")

best = np.array([0.099, 0.239, 0.428, 0.572, 0.651])          # psi_opt as psi_opt_cusp_trajectory.py has it
tuned = np.sqrt(rates(5).min() / rates(5))
on_page("N = 5: the magnitudes of psi_opt, overlap", abs((SLOW[5] * np.outer(best, best)).sum()) / (best @ best), "0.968")
for name, v, page in (("psi_opt", best, "0.155"), ("W5_full", np.ones(5), "0.069"), ("sac_tuned_W5", tuned, "0.109")):
    v = v / np.linalg.norm(v)
    U, r, top = expm(block_generator(5) * 0.005), np.outer(v, v).astype(complex).reshape(-1), 0.0
    for _ in range(4001):
        top = max([top] + [pair_cpsi(r.reshape(5, 5), i, j) for i in range(5) for j in range(i + 1, 5)])
        r = U @ r
    on_page(f"{name}: largest CPsi of any pair up to t = 20", top, page)

X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1.0, -1.0]).astype(complex)


def put(op, k, N):
    return np.kron(np.kron(np.eye(2 ** k), op), np.eye(2 ** (N - k - 1)))


def full_pairs(psi, N, dt, steps):
    """Runge-Kutta on the full density matrix; CPsi of every neighbouring pair at every step."""
    H = sum(put(P, b, N) @ put(P, b + 1, N) for P in (X, Y, Z) for b in range(N - 1))
    bits = np.array([[(s >> (N - 1 - k)) & 1 for k in range(N)] for s in range(2 ** N)])
    light = -2 * np.einsum("abk,k->ab", (bits[:, None, :] != bits[None, :, :]).astype(float), rates(N))
    f = lambda r: -1j * (H @ r - r @ H) + light * r
    r, out = np.outer(psi, psi.conj()).astype(complex), []
    for _ in range(steps + 1):
        row = []
        for i in range(N - 1):
            t = r.reshape(2 ** i, 4, 2 ** (N - i - 2), 2 ** i, 4, 2 ** (N - i - 2))
            q = np.einsum("aibajb->ij", t)
            row.append(np.trace(q @ q).real * (np.abs(q).sum() - np.abs(np.diag(q)).sum()) / 3)
        out.append(row)
        k1 = f(r); k2 = f(r + dt / 2 * k1); k3 = f(r + dt / 2 * k2); k4 = f(r + dt * k3)
        r = r + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return np.array(out)


for name, amp in (("the last site", {1: 1.0}), ("the last two sites", {1: 2 ** -0.5, 2: 2 ** -0.5})):
    psi, small = np.zeros(32, complex), np.zeros(5)
    for s, x in amp.items():
        psi[s] = x
        small[4 - int(np.log2(s))] = x
    gap = np.abs(full_pairs(psi, 5, DT, 500) - follow(5, small, 500)).max()
    check(f"N = 5, {name}: the full density matrix gives the same curve", gap < 1e-6, f"largest difference {gap:.0e}")

print("\n3. The purity a state ends with, sum of p_w^2 / C(N, w)")


def end_purity(p):
    N = len(p) - 1
    assert sum(p) == 1
    return sum(F(x) ** 2 / comb(N, w) for w, x in enumerate(p))


bell_center = [F(sum(comb(3, w - v) for v in (0, 2) if 0 <= w - v <= 3), 16) for w in range(6)]
for name, p, want in (("one excitation, N = 5", [0, 1, 0, 0, 0, 0], F(1, 5)),
                      ("Bell+center, N = 5", bell_center, F(11, 320)),
                      ("a Bell pair and one excitation, N = 5", [0, F(1, 2), 0, F(1, 2), 0, 0], F(3, 40)),
                      ("GHZ, N = 5", [F(1, 2), 0, 0, 0, 0, F(1, 2)], F(1, 2))):
    check(f"{name}: {end_purity(p)}", end_purity(p) == want)



def block(N, p, q):
    """The generator on the block of p excitations against q, cut out of the full chain."""
    H = sum(put(P, b, N) @ put(P, b + 1, N) for P in (X, Y, Z) for b in range(N - 1))
    a, b = ([s for s in range(2 ** N) if bin(s).count("1") == w] for w in (p, q))
    g = rates(N)
    light = [-2 * sum(g[k] for k in range(N) if ((x ^ y) >> (N - 1 - k)) & 1) for x in a for y in b]
    M = -1j * (np.kron(H[np.ix_(a, a)], np.eye(len(b))) - np.kron(np.eye(len(a)), H[np.ix_(b, b)].T))
    return M + np.diag(light), a, b


for w in range(6):                                # start on one configuration of the sector, evolve, compare
    M, a, _ = block(5, w, w)
    r0 = np.zeros(len(a) ** 2, complex)
    r0[0] = 1
    end = (expm(200 * M) @ r0).reshape(len(a), len(a))
    off = np.abs(end - np.eye(len(a)) / len(a)).max()
    check(f"N = 5, sector {w}: a start on one configuration ends evenly mixed over {len(a)}", off < 1e-9, f"{off:.0e}")

M, a, _ = block(5, 1, 1)                          # light on the centre alone: take the light of the other sites back
seen = np.array([[(x ^ y) >> (4 - k) & 1 for k in range(5)] for x in a for y in a])
M = M + np.diag(2 * seen[:, [0, 1, 3, 4]] @ rates(5)[[0, 1, 3, 4]])
v = np.zeros(5)
v[a.index(16)], v[a.index(1)] = 2 ** -0.5, -(2 ** -0.5)
r = (expm(200 * M) @ np.outer(v, v).reshape(-1)).reshape(5, 5)
check("N = 5, light on the centre alone: (|1_0> - |1_4>)/sqrt 2 stays pure", abs(np.trace(r @ r) - 1) < 1e-9, f"{np.trace(r @ r).real:.12f}")
even = np.where(v == 0, v, 2 ** -0.5)
r = (expm(200 * M) @ np.outer(even, even).reshape(-1)).reshape(5, 5)
check("  and with a plus sign it does not", np.trace(r @ r).real < 0.5, f"{np.trace(r @ r).real:.3f}")

never = []
for lit in range(5):                              # one lit site: how many modes of the sectors 1 to 4 never fade
    row = []
    for w in (1, 2, 3, 4):
        M, a, _ = block(5, w, w)
        seen = np.array([[(x ^ y) >> (4 - k) & 1 for k in range(5)] for x in a for y in a])
        dark = np.array([k != lit for k in range(5)])
        row.append(int((np.linalg.eigvals(M + np.diag(2 * seen[:, dark] @ rates(5)[dark])).real > -1e-9).sum()))
    never.append(row)
check("N = 5, one lit site: only the evenly mixed state stays, unless it is the centre",
      [r == [1, 1, 1, 1] for r in never] == [True, True, False, True, True], f"modes that never fade: {never}")

print("\n4. Bell+center at N = 5, pair by pair")
bell = np.array([1, 0, 0, 1]) / 2 ** 0.5
plus = np.ones(2) / 2 ** 0.5
# as simulations/ibm_april_predictions.py builds it: the Bell pair on sites 2 and 3, |+> on 0, 1 and 4
psi = np.kron(np.kron(plus, plus), np.kron(bell, plus)).astype(complex)
c = full_pairs(psi, 5, DT, 1200)


def crossing(y):
    k = np.nonzero((y[:-1] > 0.25) & (y[1:] <= 0.25))[0]
    return None if len(k) == 0 else round((k[0] + (y[k[0]] - 0.25) / (y[k[0]] - y[k[0] + 1])) * DT, 4)


for i in range(4):
    print(f"  pair ({i},{i + 1}): starts at {c[0, i]:.3f}, falls through 1/4 at t = {crossing(c[:, i])}")
print(f"  mean over the four: starts at {c[0].mean():.3f}, falls through 1/4 at t = {crossing(c.mean(axis=1))}")
check("the mean crosses where the stored run has it", abs(crossing(c.mean(axis=1)) - 0.2583) < 2e-4)
on_page("pair (0,1) crosses at", crossing(c[:, 0]), "0.199")
on_page("pair (2,3) crosses at", crossing(c[:, 2]), "0.767")
on_page("pair (2,3) rises to", c[:, 2].max(), "0.501")
check("pairs (1,2) and (3,4) stay below 1/4", c[:, [1, 3]].max() < 0.25, f"largest {c[:, [1, 3]].max():.3f}")
mean = c.mean(axis=1)
slope = np.interp(crossing(mean), DT * np.arange(len(mean)), np.gradient(mean, DT))    # at the crossing itself
on_page("slope of the mean where it crosses", -slope, "0.542")
on_page("2 / slope", -2 / slope, "3.69")

print("\n5. Between the sectors 0 and 1, and inside sector 1")
for N, between, inside in ((5, "0.167", "0.318"), (6, "0.191", "0.334"), (7, "0.173", "0.313")):
    on_page(f"N = {N}: slowest rate between sectors 0 and 1", -slowest_left(block(N, 0, 1)[0])[0].real, between)
    on_page(f"N = {N}: slowest rate inside sector 1", -slowest_left(block(N, 1, 1)[0])[0].real, inside)
for p, page in ((1, "0.283"), (2, "0.525")):
    on_page(f"N = 5: slowest rate between sectors {p} and {p + 1}", -slowest_left(block(5, p, p + 1)[0])[0].real, page)
for p in (2, 3):
    on_page(f"N = 5: slowest rate inside sector {p}", -slowest_left(block(5, p, p)[0])[0].real, "0.375")
M, a, b = block(5, 0, 1)
v = slowest_left(M)[1].conj()
# |sum_j v_j psi_0 conj(psi_j)| is largest, 1/2 times the norm of v, with half the weight on |00000>
reach = abs((v * psi[a[0]] * psi[b].conj()).sum()) / (np.linalg.norm(v) / 2)
on_page("Bell+center against the slowest mode between 0 and 1 (best pure state = 1)", reach, "0.112")

print("\n6. The two sweeps")
old = {(r["N"], r["label"]): r["slow_mode_overlap"] for r in json.load(open(SWEEP_1, encoding="utf-8"))["results"]}
for N, counts in ((5, (3, 6)), (6, (2, 3)), (7, (0, 7))):
    pairs = [(old[N, r["label"]], r["c_slow_normalized"]) for r in stored if r["N"] == N]
    f = [y / x for x, y in pairs]
    check(f"N = {N}: second over first is one factor", max(f) - min(f) < 1e-3, f"{min(f):.4f} to {max(f):.4f}")
    got = tuple(sum(p[i] >= 0.10 for p in pairs) for i in (0, 1))
    check(f"N = {N}: candidates at 0.10 or more, first and second sweep: {counts}", got == counts)

print("\ndone" if not FAILED else f"\nFAILED: {FAILED}")
sys.exit(bool(FAILED))
