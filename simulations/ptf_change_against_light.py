#!/usr/bin/env python3
"""ptf_change_against_light.py: in weak light that is there at once the painters follow both the beats and the slow fall
while the change of the bond is small against the light, and the slow fall alone when it is large against the light and
still small against J (docs/proofs/PROOF_PTF_CHANGE_AGAINST_LIGHT.md).

Uniform XY chain, J = 1, Z-dephasing at the same steady rate γ on every site, start (|vac⟩ + |ψ_k⟩)/√2, one bond changed
by δJ, window s = 4γt from 0 to 4. ln α_j is the best rescaling of time of place j, searched over the whole range and
not by a slope. x = δJ/γ.

  1. the limit γ → 0 at fixed x: the misfit of a place as a function of u = ln α/δJ, from the slow fall, the beats and
     the swing; for small x, and where there is no swing, its minimum is the first order computed elsewhere;
  2. the same against the excitation evolved and fitted;
  3. large x: the bound on the way to the slow fall, whose sum is zero for the spacings 2, 3 and 4;
  4. the light of the painters' page, γ = 0.05, where a change of 0.1 is x = 2;
  5. a change that stays while the light is far below it, which the proof does not cover.

Prints and gates; about half a minute.
"""
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.signal import czt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ptf_lit_half_closure import hopping, one_bond, spacing, waves
from ptf_slow_light_closure import at_once, beats, canvases, limit, rates, with_tempo

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

S = np.linspace(0, 4, 1601)[:, None]
WEIGHT = np.full(len(S), S[1, 0])
WEIGHT[[0, -1]] /= 2


def slow(N, k, V):
    """w_j and D_j of the slow fall, and 1 - n_j."""
    h, dh, A, dA = rates(N, V)
    h, dh, r = h[:, k - 1], dh[:, k - 1], N / (N + 1)
    n = 1 / N + (h - 1 / N) * np.exp(-r * S)
    fade, R = np.linalg.eigh(np.eye(N) - A)
    same = np.abs(fade - r) < 1e-9
    fed = np.where(same, S * np.exp(-r * S), (np.exp(-r * S) - np.exp(-fade * S)) / np.where(same, 1, fade - r))
    dn = (np.exp(-fade * S) * (R.T @ dh) + fed * (R.T @ dA @ h)) @ R.T
    return S * ((1 - n) * r * (n - 1 / N) - h * np.exp(-S) / 2), -(1 - n) * dn + dh * np.exp(-S) / 2, 1 - n


def fading(K, v):
    """exp(-K s) v for every s."""
    size, Q = np.linalg.eig(K)
    return (np.exp(-S * size) * np.linalg.solve(Q, v)) @ Q.T


def voices(N, k, V, x):
    """For every beat its frequency and the amplitude of e^{-iωt} in P_j/δJ, in the old chain and in the changed one."""
    psi, E = waves(N)
    empty = slow(N, k, V)[2]
    for pitch, pairs, shapes, drive in beats(N, k):
        light = np.eye(len(pairs)) - shapes @ shapes.T                       # what the light takes from equal pitches
        shift = np.array([(psi[:, a] @ V @ psi[:, a] - psi[:, b] @ V @ psi[:, b]).real for a, b in pairs]) * x / 4
        start, wave = np.zeros(len(pairs)), 0
        for p, (a, b) in enumerate(pairs):
            if k - 1 in (a, b):
                m = a + b - (k - 1)
                start[p] = -(psi[:, m] @ V @ psi[:, k - 1]).real / (E[k - 1] - E[m])
                wave = wave + np.exp(-S - 1j * shift[p] * S) * start[p] * shapes[p]
        rung = 4j / (pitch * x) * drive
        yield pitch, -2 * empty * (fading(light, rung) @ shapes), -2 * empty * (fading(light + 1j * np.diag(shift), rung + start) @ shapes) + wave


def answer(N, k, V, x):
    """u_j = ln α_j/δJ in the limit, and how far from the first order of the slow fall it can lie at most, sqrt(2R/W).
    The search goes three times as far."""
    size, middle, parts = WEIGHT @ slow(N, k, V)[0] ** 2, limit(N, k, V), list(voices(N, k, V, x))
    if not parts:                                                            # two places: a bond moves no wave
        return middle, np.zeros(N)
    bound = np.sqrt(2 * sum(WEIGHT @ np.abs(old * new) for _, old, new in parts) / size)
    step = 1 / (20 * max(8, abs(x)))
    half = int(3 * bound.max() / step) + 20
    away = step * np.arange(-half, half + 1)
    miss = np.array(size * away[:, None] ** 2)                               # ∫(u w - D)², less its smallest value
    for pitch, old, new in parts:
        turned = new.conj() * old * np.exp(-1j * pitch * middle * x * S / 4) * WEIGHT[:, None]
        turn = pitch * x / 4 * S[1, 0]                                       # Σ_s e^{-i turn away s} turned, for all u
        miss -= czt(turned, len(away), np.exp(-1j * turn * step), np.exp(1j * turn * away[0]), axis=0).real
    q, j = miss.argmin(0), np.arange(N)
    assert (np.abs(away[q]) <= bound + step).all()                           # algebra, (2) of the page: a slip in this code would show
    a, b, c = miss[q - 1, j], miss[q, j], miss[q + 1, j]
    return middle + away[q] + step * (a - c) / (2 * (a - 2 * b + c)), bound


def fitted(N, k, changes, g, low, high, dt=0.05, look=0.25):
    """ln α_j of the excitation evolved, one row for each change, by a search from low to high."""
    H, psi, every = hopping(N), waves(N)[0][:, k - 1], int(round(look / dt))
    t, P, _ = canvases([H + V for V in changes], psi, at_once(g), 4.0, dt)
    long, old, slope = canvases([H], psi, at_once(g), 4.0 * high * 1.01, dt)
    tries, out = np.linspace(np.log(low), np.log(high), 801), np.zeros((len(changes), N))
    share = np.ones(len(t[::every]))                                         # the two ends of the window count half
    share[[0, -1]] = 0.5
    for j in range(N):
        curve = CubicHermiteSpline(long, old[0, :, j], slope[0, :, j])
        seen = curve(np.outer(np.exp(tries), t[::every]))
        for i in range(len(changes)):
            best = tries[((seen - P[i, ::every, j]) ** 2 @ share).argmin()]
            near = best + (tries[1] - tries[0]) * np.linspace(-1, 1, 21)     # the valley found, looked at closely
            miss = (curve(np.outer(np.exp(near), t[::every])) - P[i, ::every, j]) ** 2 @ share
            q = min(max(int(miss.argmin()), 1), 19)
            a, b, c = miss[q - 1:q + 2]
            out[i, j] = near[q] + (near[1] - near[0]) * (a - c) / (2 * (a - 2 * b + c))
    return out


def halves(N, k, V, sizes, g, **how):
    """(ln α(+δJ) - ln α(-δJ))/2 and (ln α(+δJ) + ln α(-δJ))/2 for every size of the change."""
    L = fitted(N, k, [s * d * V for d in sizes for s in (1, -1)], g, **how)
    return (L[::2] - L[1::2]) / 2, (L[::2] + L[1::2]) / 2


def check_small():
    print("1. A change small against the light: the first order, slow fall and tempos weighted with their shares")
    for k in (2, 4):
        u = np.array([[answer(7, k, one_bond(7, b), x)[0] for b in range(3)] for x in (0.1, 0.05, 0.025)])
        law = np.linalg.norm(u[0] - u[1]) / np.linalg.norm(u[1] - u[2])      # 4, if the way there goes with x²
        none = (4 * u[2] - u[1]) / 3
        off = np.abs(none - [with_tempo(7, k, one_bond(7, b))[0] for b in range(3)]).max()
        print(f"   N = 7, ψ_{k}: x = 0.1, 0.05 and 0.025 taken to 0 lie within {off:.1e} at every place and bond; steps in the ratio {law:.2f}")
        assert abs(law - 4) < 0.1 and off < 5e-4                             # with_tempo sums over steps of 0.005 in s


def check_sweep():
    print("2. Σ_j ln α_j / δJ against x = δJ/γ, N = 7: the limit, and the excitation evolved and fitted at γ = 0.0005")
    sizes, g = (0.25, 1, 2, 4, 8, 16), 0.0005
    print("        x =         " + "".join(f"{x:8g}" for x in sizes) + "   slow fall")
    for k in (1, 2, 3, 4):
        for b in range(3):
            V = one_bond(7, b)
            u = np.array([answer(7, k, V, x)[0] for x in sizes])
            assert np.abs(answer(7, k, V, -2)[0] - u[2]).max() < 1e-9             # the limit is the same for +δJ and -δJ
            print(f"   ψ_{k}, bond {b + 1}: limit " + "".join(f"{v:+8.2f}" for v in u.sum(1)) + f"   {limit(7, k, V).sum():+.2f}")
            if (k, b) in ((1, 0), (2, 1), (4, 0)):
                seen, one = (v / (np.array(sizes)[:, None] * g) for v in halves(7, k, V, [x * g for x in sizes], g, low=0.85, high=1.17, dt=0.1, look=0.25))
                print("               evolved" + "".join(f"{v:+8.2f}" for v in seen.sum(1)) + f"   half of +δJ less -δJ: largest distance at any place " +
                      f"{np.abs(seen - u).max():.3f}, at x = 16 +δJ and -δJ are {np.abs(one[-1]).max():.2f} to either side of it")
                assert np.abs(seen - u).max() < 0.01


def check_large():
    print("3. A change large against the light, for the spacings 2, 3 and 4: largest |Σ_j ln α_j/δJ| over the bonds, and the")
    print("   largest K over the places and bonds, |u_j - f_j°| <= K/x")
    sizes = (10, 40, 160)
    for N in range(2, 12):
        for k in range(1, (N + 1) // 2 + 1):
            if spacing(N, k) in (2, 3, 4):
                u, bound = (np.array(v) for v in zip(*[zip(*[answer(N, k, one_bond(N, b), x) for b in range(N // 2)]) for x in sizes]))
                most, K = np.abs(u.sum(2)).max(1), bound[0].max() * sizes[0]
                assert max(abs(limit(N, k, one_bond(N, b)).sum()) for b in range(N // 2)) < 1e-9
                fall = bound[1:] / bound[:-1] if N > 2 else np.full(1, 1 / 4)          # what four times x leaves of the bound
                swing = spacing(N, k) == 4 and (N + 1) % 12 == 0
                one = np.abs(fall - 1 / 4) < 1e-9                                       # place by place: a quarter, or more where
                assert ((one | (fall > 1 / 4)).all() and (fall > 0.4).any()) if swing else one.all()      # a swing is heard
                assert most[-1] < 0.03
                print(f"   N = {N:2d}, ψ_{k}, spacing {spacing(N, k)}: " + ", ".join(f"{v:.4f} at x = {x}" for v, x in zip(most, sizes)) +
                      (f"; a swing, 4x leaves up to {fall.max():.2f} of the bound" if swing else f"; K = {K:.1f}"))
    jump = [answer(7, 1, one_bond(7, 0), x)[0][3] for x in (8.5, 9)]
    print(f"   N = 7, ψ_1, bond 1, place 4: ln α/δJ = {jump[0]:+.2f} at x = 8.5, {jump[1]:+.2f} at x = 9")
    assert abs(jump[0] - jump[1]) > 1


def check_painters():
    print("4. The painters' light, γ = 0.05, N = 7: Σ_j ln α_j/δJ from ±δJ, and what ±δJ have in common, Σ_j ln α_j")
    sizes = (0.01, 0.05, 0.1, 0.15)
    print("        δJ =      " + "".join(f"{d:8g}" for d in sizes) + "    common" + "".join(f"{d:8g}" for d in sizes))
    for k in (1, 2, 3, 4):
        for b in range(3):
            odd, even = (v.sum(1) for v in halves(7, k, one_bond(7, b), sizes, 0.05, low=0.25, high=4, dt=0.025, look=0.1))
            print(f"   ψ_{k}, bond {b + 1}:     " + "".join(f"{v:+8.2f}" for v in odd / sizes) + "          " + "".join(f"{v:+8.3f}" for v in even))
            assert even[2] > 0
            if b == 0 and k < 4:                               # the table of the painters' page, J_mod = 0.9 and 1.1
                assert np.abs(np.array([even[2] - odd[2], even[2] + odd[2]]) - {1: (-0.004, 0.048), 2: (0.041, 0.001), 3: (0.049, 0.003)}[k]).max() < 2e-3


def check_fixed():
    print("5. A change that stays, δJ = 0.02, in light of 0.0002, N = 7, bond 1: half of +δJ less -δJ against the slow fall")
    for k in (1, 4):
        V = one_bond(7, 0)
        seen = halves(7, k, V, (0.02,), 0.0002, low=0.8, high=1.25, dt=0.1, look=1.0)[0][0] / 0.02
        print(f"   ψ_{k}: sum {seen.sum():+.3f}, slow fall {limit(7, k, V).sum():+.3f}, largest distance at any place {np.abs(seen - limit(7, k, V)).max():.3f}")
        assert np.abs(seen - limit(7, k, V)).max() < 0.01


if __name__ == "__main__":
    check_small()
    check_sweep()
    check_large()
    check_painters()
    check_fixed()
