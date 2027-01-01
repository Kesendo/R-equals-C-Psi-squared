#!/usr/bin/env python3
"""ptf_shifts_and_closure.py: what the painters' closure and their mechanism rest on
(hypotheses/PERSPECTIVAL_TIME_FIELD.md).

Uniform XY chain, J = 1, light γ₀ = 0.05 on every seat, start (|vac⟩ + |ψ_k⟩)/√2, purity curves
compared on 0 <= t <= 20. One bond is changed by δJ, α_i is the time rescaling of seat i.

  1. the closure Σ_i ln α_i at δJ = ±0.1 for every bond of seven seats, and its largest value over
     |δJ| <= 0.1, by a fit that first looks over the whole range of α; the end bond for five to nine
     seats as well;
  2. the slope of Σ_i ln α_i at δJ = 0 split by what the bond does to the generator: it shifts the
     eigenvalues of L (the part of V_L that stays inside each eigenspace) or it mixes the
     eigenvectors (the rest), seat by seat. Some eigenvalues lie within 1e-5 to 6e-5 of each other,
     and a bond changed by more than that treats them as one, so the split is read twice;
  3. the modes at decay rate 2γ₀: how many, at which frequencies, and what a bond does to them;
  4. the same numbers when the light rises slowly instead of being there from the first moment.

Prints only; about a quarter of a minute.
"""
import sys

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

import eq021_c1_parts as parts
from c1_bond_pull import by_bond, change, norm, own_motion, purities, second_solver, setting

GAMMA, WINDOW, N7 = 0.05, 20, 7
np.set_printoptions(linewidth=170, suppress=True)


def chain(N, b=0, d=0.0):
    J = np.ones(N - 1)
    J[b] += d
    return J


def rescaling(base, new, step):
    """α of every seat, the best over the whole range 0.3 to 3.5, and the misfit of every seat."""
    grid, t = np.arange(len(base)) * step, np.arange(len(new)) * step
    alpha, miss = [], []
    for i in range(base.shape[1]):
        curve = CubicSpline(grid, base[:, i])
        off = lambda a: ((curve(np.minimum(a * t, grid[-1])) - new[:, i]) ** 2).mean()
        tries = np.geomspace(0.3, 3.5, 161)
        k = min(max(int(np.argmin([off(a) for a in tries])), 1), len(tries) - 2)
        best = minimize_scalar(off, bounds=(tries[k - 1], tries[k + 1]), method="bounded", options={"xatol": 1e-10})
        alpha.append(best.x)
        miss.append(best.fun ** 0.5)
    return np.array(alpha), np.array(miss)


def closure(start, b, rise=0.0, d=0.1, N=N7):
    base = purities(chain(N), GAMMA, 4 * WINDOW, 0, rise, start=start)
    new = [purities(chain(N, b, s * d), GAMMA, WINDOW, 0, rise, start=start) for s in (-1, 1)]
    fits = [rescaling(base, P, 0.1) for P in new]
    size = [((P - base[:len(P)]) ** 2).mean(0) for P in new]                         # of the change itself
    taken = [1 - (m ** 2).sum() / s.sum() for (_, m), s in zip(fits, size)]
    return [np.log(a).sum() for a, _ in fits], max(m.max() for _, m in fits), fits[1][0], max(s.max() for s in size) ** 0.5, taken


def closure_over_window(start, b):
    base = purities(chain(N7), GAMMA, 4 * WINDOW, start=start)
    steps = [k / 100 for k in range(-10, 11) if k]
    sums = [np.log(rescaling(base, purities(chain(N7, b, d), GAMMA, WINDOW, start=start), 0.1)[0]).sum() for d in steps]
    k = int(np.argmax(np.abs(sums)))
    return abs(sums[k]), steps[k]


def plus_purities(J, window, rise=0.0, dt=0.05, every=2):
    """|+⟩ on every seat: the whole space, not one excitation."""
    N = len(J) + 1
    x = np.arange(2 ** N)
    H = np.zeros((2 ** N, 2 ** N))
    for b, strength in enumerate(J):
        pair = (1 << (N - 1 - b)) | (1 << (N - 2 - b))
        for y in x[np.isin(x & pair, [1 << (N - 1 - b), 1 << (N - 2 - b)])]:
            H[y ^ pair, y] += strength
    E, V = np.linalg.eigh(H)
    half = (V * np.exp(-1j * E * dt / 2)) @ V.T
    apart = np.array([[bin(a ^ b).count("1") for b in x] for a in x])
    rho, out = np.full((2 ** N, 2 ** N), 2.0 ** -N, complex), []
    empty = [x[(x >> (N - 1 - i)) & 1 == 0] for i in range(N)]
    for k in range(int(round(window / dt)) + 1):
        if k % every == 0:
            a = np.array([rho[z, z].sum().real for z in empty])
            c = np.array([rho[z, z | (1 << (N - 1 - i))].sum() for i, z in enumerate(empty)])
            out.append(a ** 2 + (1 - a) ** 2 + 2 * np.abs(c) ** 2)
        s = min(1.0, (k + 0.5) * dt / rise) if rise else 1.0
        rho = half @ rho @ half.conj().T
        rho = half @ (rho * np.exp(-2 * GAMMA * s * s * (3 - 2 * s) * dt * apart)) @ half.conj().T
    return np.array(out)


def answer(run, N, b, d=1e-3):
    """c_1(b) by a finite step and any solver run(J) -> curves on a grid over the window."""
    P, up, down = (run(chain(N, b, s * d)) for s in (0, 1, -1))
    t = np.linspace(0, WINDOW, len(P))[:, None]
    w = t * np.gradient(P, t[:, 0], axis=0, edge_order=2)
    return ((up - down) / (2 * d) * w).sum(0) / (w ** 2).sum(0)


def check_closure():
    print("Σ ln α_i at δJ = -0.1, +0.1 on seven seats, by bond; largest misfit of a seat's curve")
    table = {}
    for start in range(1, 5):
        rows = [closure(start, b) for b in range(3)]
        table[start] = np.array([r[0] for r in rows])
        print(f"   ψ_{start}  " + "   ".join(f"bond {b}: {r[0][0]:+.3f}, {r[0][1]:+.3f}" for b, r in enumerate(rows))
              + f"   misfit up to {max(r[1] for r in rows):.4f}, change up to {min(r[3] for r in rows):.4f} .. {max(r[3] for r in rows):.4f}"
              + f", share of it taken away {min(min(r[4]) for r in rows):.2f} .. {max(max(r[4]) for r in rows):.2f}")
        assert max(r[1] for r in rows) < 5e-3
        if start == 1:
            print("        α at the end bond, δJ = +0.1:", np.round(rows[0][2], 3))
            c = answer(lambda J: purities(J, GAMMA, WINDOW), N7, 0)
            for d in (-0.1, -0.05, 0.05, 0.1):
                a, _ = rescaling(purities(chain(N7), GAMMA, 4 * WINDOW), purities(chain(N7, 0, d), GAMMA, WINDOW), 0.1)
                print(f"        ln α beside its first order c·δJ at the end bond, δJ = {d:+.2f}:", np.round(np.log(a) - c * d, 3) + 0.0)
                off = np.abs(np.log(a) - c * d)
                assert off.argmax() == 4 and off[4] > 0.06 if abs(d) > 0.07 else off.max() < 0.01  # seat 4 leaves most
        largest = [closure_over_window(start, b) for b in range(3)]
        print("        largest |Σ| over 0 < |δJ| <= 0.1, at δJ: " + "   ".join(f"bond {b}: {s:.3f}, {d:+.2f}" for b, (s, d) in enumerate(largest)))
        assert largest[0][0] < 0.06 if start < 4 else largest[0][0] > 0.25
    base = purities(chain(N7), GAMMA, 4 * WINDOW, start=4)
    alpha = [rescaling(base, purities(chain(N7, 0, d), GAMMA, WINDOW, start=4), 0.1)[0][0] for d in (-0.03, -0.05, -0.1)]
    print("   ψ_4, seat 0, α at δJ = -0.03, -0.05, -0.1:", np.round(alpha, 2), "  its purity at t = 0:", base[0, 0].round(3),
          " from t = 10 on:", base[100:201, 0].min().round(4), "to", base[100:201, 0].max().round(4))
    base = plus_purities(chain(N7), 2 * WINDOW)
    fits = [[rescaling(base, plus_purities(chain(N7, b, d), WINDOW), 0.1) for d in (-0.1, 0.1)] for b in range(3)]
    plus = np.array([[np.log(a).sum() for a, _ in row] for row in fits])
    still = base[:10 * WINDOW + 1]
    share = [1 - (m ** 2).sum() / ((plus_purities(chain(N7, b, d), WINDOW) - still) ** 2).mean(0).sum()
             for b, row in enumerate(fits) for d, (_, m) in zip((-0.1, 0.1), row)]
    print("   |+⟩^7 " + "   ".join(f"bond {b}: {r[0]:+.3f}, {r[1]:+.3f}" for b, r in enumerate(plus))
          + f"   misfit up to {max(m.max() for row in fits for _, m in row):.4f}, share of the change taken away {min(share):.2f} .. {max(share):.2f}")
    other = {N: np.array([closure(start, 0, N=N)[0] for start in (1, 2, 3)]) for N in (5, 6, 8, 9)}
    for N, sums in other.items():
        print(f"   {N} seats, end bond  " + "   ".join(f"ψ_{k + 1}: {r[0]:+.3f}, {r[1]:+.3f}" for k, r in enumerate(sums)))
        assert 0.06 < np.abs(sums[0]).max() < 0.1 and 0.08 < np.abs(sums[1:]).max()
    # the stored fits at the end bond: psi*_summary.json, plus7_summary.json, finer_Jmod_summary.json
    for start, want in {1: (-0.004, 0.048), 2: (0.041, 0.001), 3: (0.049, 0.003), 4: (0.270, -0.012)}.items():
        assert np.abs(table[start][0] - want).max() < 5e-3
    assert np.abs(plus[0] - (-0.130, 0.128)).max() < 2e-3
    assert max(np.abs(table[s][0]).max() for s in (1, 2, 3)) < 0.051                 # the end bond
    assert all(np.abs(table[s][1:]).max() > 0.15 for s in (1, 2, 3, 4) if s != 2) and np.abs(table[2][2]).max() > 0.15
    assert np.abs(plus).max() < 0.135


def inside(L, V, near):
    """The part of V inside the eigenspaces of L, eigenvalues nearer than `near` taken as one: it shifts
    eigenvalues and turns no eigenspace."""
    w, R = np.linalg.eig(L)
    W = np.linalg.inv(R)
    return R @ ((W @ V @ R) * (np.abs(w[:, None] - w[None, :]) < near)) @ W


def check_split():
    print("\nThe slope c_1 of Σ ln α_i: eigenvalue shifts of L (with eigenvalues within 1e-4 as one) + mixing")
    setting(GAMMA, WINDOW)
    for N in (5, 6, 7):
        L, F = parts.blocks(parts.hopping(N))
        for start in range(1, (N + 1) // 2 + 1):
            slow, beat = own_motion(N, parts.TIMES, start)
            w = slow + beat
            read = lambda D: (D * w).sum(0) / (w ** 2).sum(0)
            line = []
            for b in range(N // 2):
                V = parts.bond(N, b)
                VL, VF = parts.lift(V), -1j * V
                DL, DF = inside(L, VL, 1e-6), inside(F, VF, 1e-6)
                assert np.abs(DL - inside(L, VL, 1e-9)).max() < 1e-9
                whole = read(by_bond(N, V, start))
                shift, rough = read(change(N, DL, DF, start)), read(change(N, inside(L, VL, 1e-4), DF, start))
                assert np.abs(shift - shift[::-1]).max() < 1e-7 > np.abs(rough - rough[::-1]).max()  # no left, no right
                assert np.abs(whole - whole[::-1]).max() > 0.1 or 2 * b == N - 2
                turned = read(change(N, 0 * L, DF, start))
                assert np.abs(turned).max() < 1e-9                                   # φ turns as a whole: unseen
                line.append(f"bond {b}: {whole.sum():+.3f} = {shift.sum():+.3f} ({rough.sum():+.3f}) {(whole - shift).sum():+.3f}")
                if start == 1:
                    (en, _), (_, vf) = parts.parts(N, V)
                    mixed = read(change(N, 0 * L, VF - DF))
                    assert np.abs(mixed - vf).max() < 1e-9                           # the split of EQ-021, coherence
                    if b == 0:
                        assert abs(en.sum() - shift.sum()) > 0.01                    # and another one in the populations
                        print(f"{N} seats, ψ_1, end bond, by seat: shifts {np.round(shift, 2) + 0.0} ({np.round(rough, 2) + 0.0}) mixing {np.round(whole - shift, 2) + 0.0}")
            print(f"{N} seats, ψ_{start}  " + "   ".join(line))


def ladder_block(N, n):
    """Generator of the block |n excitations⟩⟨n+1 excitations|, and the change by each bond."""
    from itertools import combinations
    rows, cols = ([sum(1 << i for i in c) for c in combinations(range(N), m)] for m in (n, n + 1))

    def hop(states, b):
        at, H = {s: i for i, s in enumerate(states)}, np.zeros((len(states),) * 2)
        for s in states:
            if (s >> b & 1) != (s >> (b + 1) & 1):
                H[at[s ^ (3 << b)], at[s]] = 1
        return H
    lift = lambda b: -1j * (np.kron(hop(rows, b), np.eye(len(cols))) - np.kron(np.eye(len(rows)), hop(cols, b)))
    bonds = [lift(b) for b in range(N - 1)]
    apart = np.array([bin(r ^ c).count("1") for r in rows for c in cols])
    return sum(bonds) - 2 * GAMMA * np.diag(apart), bonds


def check_slow():
    print("\nThe modes at decay rate 2γ₀ in the block of n and n + 1 excitations, and their first-order shift by bond 0, 1, 2")
    for N, blocks in ((5, range(5)), (6, (0, 1, 2)), (7, (0, 1))):
        E = 2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1))
        M = parts.modes(N)
        still = 0
        for n in blocks:
            L, bonds = ladder_block(N, n)
            w, R = np.linalg.eig(L)
            W = np.linalg.inv(R)
            floor = np.where(np.abs(w.real + 2 * GAMMA) < 1e-9)[0]
            floor = floor[np.argsort(-w[floor].imag)]
            assert len(floor) == N and np.abs(w[floor].imag - E).max() < 1e-9        # one per mode of the chain
            assert np.abs(np.delete(w.real, floor) + 2 * GAMMA).min(initial=1) > 0.02
            still += (np.abs(w[floor]) < 2 * GAMMA + 1e-9).sum()
            for b in range(N // 2):
                move = np.einsum("ij,jk,ki->i", W[floor], bonds[b], R[:, floor])
                assert np.abs(move - 2j * M[:, b] * M[:, b + 1]).max() < 1e-9         # frequency only, no decay
                assert abs(move.sum()) < 1e-9 < 0.1 < np.abs(move).max()              # and the shifts cancel in the sum
        assert still == (len(blocks) if N % 2 else 0)
        print(f"{N} seats, n = {list(blocks)}: {N} in each block, frequencies {np.round(E, 3) + 0.0}; the frequency shifts, "
              + ", ".join(f"bond {b} {np.round(2 * M[:, b] * M[:, b + 1], 3) + 0.0}" for b in range(N // 2)))
    print("   7 seats, one per mode in each of 7 blocks and their adjoints: 2·7·7 = 98, at frequency 0 stand 2·7 = 14")


def check_light():
    print("\nLight that rises smoothly over the time 0, 4, 8 instead of being there from the first moment: c_1 by bond")
    for N in range(4, 8):
        for start in range(1, (N + 1) // 2 + 1):
            c1 = {rise: np.array([answer(lambda J: purities(J, GAMMA, WINDOW, 0, rise, start=start), N, b).sum()
                                  for b in range(N // 2)]) for rise in (0, 4, 8)}
            print(f"{N} seats, ψ_{start}  " + "   ".join(f"{r}: {np.round(v, 2) + 0.0}" for r, v in c1.items()))
            if start == 1:
                assert c1[0][0] > 0.85 and c1[4][0] < 0 and c1[8][0] < 0 and c1[0][-1] < 0 < min(c1[4][-1], c1[8][-1])
    print("7 seats, c_1 by bond when the light rises over 2, 3, 5, 6:")
    for start in (1, 4):
        row = {rise: [answer(lambda J: purities(J, GAMMA, WINDOW, 0, rise, start=start), N7, b).sum() for b in range(3)] for rise in (2, 3, 5, 6)}
        print(f"   ψ_{start}  " + "   ".join(f"{r}: {np.round(v, 2) + 0.0}" for r, v in row.items()))
        assert abs(row[3][0] - {1: -0.15, 4: 1.41}[start]) < 0.02 and abs(row[5][0] - {1: -1.28, 4: -0.33}[start]) < 0.02
    seats = [answer(lambda J: purities(J, GAMMA, WINDOW, 0, rise), N7, 0) for rise in (0, 4)]
    print("7 seats, ψ_1, end bond, by seat:", *(np.round(s, 2) + 0.0 for s in seats))
    assert abs(seats[0][3]) < 0.05 < 0.8 < abs(seats[1][3])
    plus = [answer(lambda J: plus_purities(J, WINDOW, rise), N7, 0).sum() for rise in (0, 4, 8)]
    print("|+⟩^7, end bond:", np.round(plus, 2))
    assert 1.25 < plus[0] < plus[1] < plus[2] < 2
    for start in (1, 2, 3):
        risen = {rise: closure(start, 0, rise)[0] for rise in (4, 8)}
        print(f"Σ ln α_i at δJ = -0.1, +0.1, ψ_{start}, end bond:  "
              + "   ".join(f"{rise}: {np.round(v, 3)}" for rise, v in risen.items()))
        assert np.abs(risen[4]).max() > 0.09 if start == 1 else np.abs(risen[4]).max() < 0.05
    print("The populations' letters of all bonds, ψ_1: conditioning, and |sum of the letters| / sum of their lengths")
    for N in (5, 7, 9):
        row = []
        for rise in (0, 4, 8):
            run = lambda J: second_solver(J, GAMMA, WINDOW, 0, rise, every=5)[0][1:]
            letters = np.array([(run(chain(N, b, 1e-3)) - run(chain(N, b, -1e-3))).ravel() / 2e-3 for b in range(N - 1)])
            size = np.linalg.norm(letters, axis=1)
            row.append((np.linalg.svd(letters / size[:, None], compute_uv=False)[-1], norm(letters.sum(0)) / size.sum()))
        print(f"{N} seats  " + "   ".join(f"{r}: {c:.3f}, {k:.3f}" for r, (c, k) in zip((0, 4, 8), row)))
        assert row[0][0] > 2 * row[1][0] > 2 * row[2][0]


if __name__ == "__main__":
    check_closure()
    check_split()
    check_slow()
    check_light()
