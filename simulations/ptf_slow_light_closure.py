#!/usr/bin/env python3
"""ptf_slow_light_closure.py: in weak light that comes up slowly the whole canvas closes for the same waves as its lit half
(docs/proofs/PROOF_PTF_SLOW_LIGHT_CLOSURE.md).

Uniform XY chain, J = 1, the same Z-dephasing γ(t) on every site, start (|vac⟩ + |ψ_k⟩)/√2, places j = 1..N,
s(t) = 4∫γ. The purity of place j is P_j = ½ + ½(1 - n_j)² + ½|φ_j|² e^{-s}, n_j the density of the one excitation. In
weak light without beats n = Σ_m p_m h_m with h_m(j) = ψ_m(j)², and dn/ds = -n + A n, A = Σ_m h_m h_mᵀ. The nodes are
the places where ψ_k is zero, d = (N+1)/gcd(k, N+1) bonds apart, and here they are counted.

  1. the rate equation: A for the chain, and what its first order under a bond does to the groups of equal height;
  2. the limit: Σ_j f_j at every bond, every wave, N = 2 to 12;
  3. the same by evolving the excitation in light that is there at once and in light that comes up slowly, and, place
     by place, how the second goes to the limit;
  4. what the beats leave in light that is there at once: the tempo of each beat, weighted with its share;
  5. what the closure needs: other changes, other courses of the light, other light on the nodes.

Prints and gates; about half a minute.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ptf_final_canvas as canvas
from ptf_lit_half_closure import hopping, one_bond, spacing, waves, evolve

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


def rates(N, V):
    """h_m as columns, their first order under V, A and its first order."""
    psi, E = waves(N)
    gap = E[None, :] - E[:, None] + np.eye(N)
    mix = (psi.T @ V @ psi) / gap * (1 - np.eye(N))            # δψ_m = Σ_l ψ_l V_lm / (E_m - E_l)
    h, dh = psi ** 2, 2 * (psi * (psi @ mix)).real
    return h, dh, h @ h.T, dh @ h.T + h @ dh.T


def groups(N, k):
    """The places by the height of ψ_k: one group besides the nodes for d = 2 and 3, two for d = 4."""
    height = np.round(waves(N)[0][:, k - 1] ** 2 * (N + 1), 9)
    return [height == x for x in np.unique(height)]


STEADY = np.linspace(0, 4, 801)
STEADY = STEADY, STEADY, 1 + 0 * STEADY                        # t in units of 1/(4γ), s, ds/dt


def limit(N, k, V, course=STEADY):
    """First orders f_j in weak light without beats; course is (t, s, ds/dt) on an even grid of t."""
    t, s, pace = (x[:, None] for x in course)
    h, dh, A, dA = rates(N, V)
    h, dh, r = h[:, k - 1], dh[:, k - 1], N / (N + 1)
    n = 1 / N + (h - 1 / N) * np.exp(-r * s)
    fade, R = np.linalg.eigh(np.eye(N) - A)                    # dδn/ds = -(1 - A) δn + δA h_k e^{-rs}, mode by mode
    same = np.abs(fade - r) < 1e-9
    fed = np.where(same, s * np.exp(-r * s), (np.exp(-r * s) - np.exp(-fade * s)) / np.where(same, 1, fade - r))
    dn = (np.exp(-fade * s) * (R.T @ dh) + fed * (R.T @ dA @ h)) @ R.T
    w = t * pace * ((1 - n) * r * (n - 1 / N) - h * np.exp(-s) / 2)
    D = -(1 - n) * dn + dh * np.exp(-s) / 2
    return (D * w).sum(0) / (w ** 2).sum(0)


def check_rates():
    print("1. The rate equation")
    for N in range(2, 31):
        h, _, A, _ = rates(N, one_bond(N, 0))
        flat = (np.ones((N, N)) + (np.eye(N) + np.eye(N)[::-1]) / 2) / (N + 1)
        assert np.abs(A - flat).max() < 1e-12
        for k in range(1, N + 1):
            d, g, node = spacing(N, k), (N + 1) // spacing(N, k), np.arange(1, N + 1) * k % (N + 1) == 0
            want = np.array([0 if m % g == 0 else 1 / d for m in range(1, N + 1)])
            assert np.abs(node @ h - want).max() < 1e-12       # every wave has weight 1/d on the nodes, or none
    print("   N = 2 to 30: A = (all ones + ½(1 + mirror))/(N+1), and every wave has the weight 1/d on the nodes of ψ_k, or none")
    for N in range(2, 17):
        for k in range(1, N + 1):
            left = []
            for b in range(N - 1):
                h, dh, A, dA = rates(N, one_bond(N, b))
                feed = dA @ h[:, k - 1]
                assert np.abs(dA.sum(0)).max() < 1e-12
                left += [feed[h[:, k - 1] < 1e-12]] + [feed[g].sum(keepdims=True) for g in groups(N, k)]
            left = np.abs(np.concatenate(left)).max()
            assert left < 1e-12 if spacing(N, k) in (2, 3, 4) else left > 1e-3, (N, k, left)
    print("   N = 2 to 16: one bond changed feeds no node and no group of equal height exactly for the spacings 2, 3 and 4")


def check_limit():
    print("2. Weak light without beats, one bond changed: largest |Σ_j f_j| over the bonds, all places counted")
    for N in range(2, 13):
        row = []
        for k in range(1, (N + 1) // 2 + 1):
            f = np.array([limit(N, k, one_bond(N, b)) for b in range(N - 1)])
            size, closes = np.abs(f.sum(1)).max(), spacing(N, k) in (2, 3, 4)
            assert size < 1e-10 if closes else size > 0.1, (N, k, size)
            if closes:
                assert max(np.abs(f[:, g].sum(1)).max() for g in groups(N, k)) < 1e-10      # each group by itself
                assert np.abs(f[:, np.arange(1, N + 1) * k % (N + 1) == 0]).max(initial=0) < 1e-10   # each node by itself
            row.append(f"ψ_{k} {size:.2f}" + "*" * closes)
        print(f"   N = {N:2d}: " + "  ".join(row))
    print("   (* closes; ψ_{N+1-k} is as ψ_k)")
    print("   N = 7, ψ_4, end bond, by place:", np.round(limit(7, 4, one_bond(7, 0)), 2) + 0.0)


def canvases(Hs, psi, rate, top, dt=0.0125, glass=None):
    """For each of the chains Hs: t, the purity of every place and its slope, by half a step of H, a step of the light,
    half a step of H, until s = top. The slope is the exact one for the state at hand. glass is a factor on the light
    of each place; s counts the light without it."""
    glass = np.ones(len(psi)) if glass is None else np.asarray(glass, float)
    Hs = np.array(Hs)
    E, U = np.linalg.eigh(Hs)
    half = np.einsum("hab,hb,hcb->hac", U, np.exp(-1j * E * dt / 2), U.conj())
    back, off = half.conj().transpose(0, 2, 1), 1 - np.eye(len(psi))
    rho = np.array([np.outer(psi, psi)] * len(Hs)).astype(complex)
    phi, s, i, out = np.array([psi] * len(Hs)).astype(complex)[:, :, None], 0.0, 0, []
    while s < top:
        n, lit = np.einsum("haa->ha", rho).real, np.abs(phi[:, :, 0]) ** 2 * np.exp(-s) / 2
        flow = 2 * (Hs * rho.transpose(0, 2, 1)).sum(2).imag
        lit_flow = np.exp(-s) * (phi.conj() * (Hs @ phi))[:, :, 0].imag - 4 * rate(i * dt) * glass * lit
        out.append((0.5 + (1 - n) ** 2 / 2 + lit, -(1 - n) * flow + lit_flow))
        step = 4 * rate((i + 0.5) * dt) * dt
        rho = half @ ((half @ rho @ back) * (1 - off + off * np.exp(-step * np.add.outer(glass, glass) / 2))) @ back
        phi, s, i = half @ (np.exp(-step * (glass - 1) / 2)[:, None] * (half @ phi)), s + step, i + 1
    P, slope = np.array(out).transpose(1, 2, 0, 3)             # chain, time, place
    return dt * np.arange(i), P, slope


def evolved(N, k, changes, rate, top=4.0, e=1e-4, dt=0.0125, glass=None):
    """f_j, one row for each of the changes."""
    H = hopping(N)
    t, P, slope = canvases([H] + [H + d * V for V in changes for d in (e, -e)], waves(N)[0][:, k - 1], rate, top, dt, glass)
    w = t[:, None] * slope[0]
    return (((P[1::2] - P[2::2]) / (2 * e)) * w).sum(1) / (w ** 2).sum(0)


def at_once(g):
    return lambda t: g


def slowly(g):
    """From zero to g over the time 1/(2g), as 3x² - 2x³."""
    return lambda t: g * (lambda x: x * x * (3 - 2 * x))(min(1, 2 * g * t))


def slow_course(top=4.0):
    """The same rise for the limit, t in units of 1/(4g)."""
    t = np.linspace(0, top + 1, 4001)
    x = np.minimum(1, t / 2)
    s = np.where(t < 2, 2 * (x ** 3 - x ** 4 / 2), t - 1)
    return t, s, x * x * (3 - 2 * x)


def check_evolved():
    print("3. The excitation evolved, N = 7, Σ_j f_j at the three bonds, all seven places counted")
    rho = canvas.pure(np.eye(8)[0], canvas.mode(3, 1))         # the two blocks against the whole density matrix
    rate = lambda t: 0.1 * (1 - np.exp(-t))
    P = (1 + (evolve(canvas.chain(3), rho, lambda t: rate(t) * np.ones(3), np.arange(0, 5.01, 0.5)) ** 2).sum(2)) / 2
    t, two, slope = canvases([hopping(3)], waves(3)[0][:, 0], rate, 1.9, dt=0.01)
    two, slope = two[0], slope[0]
    assert np.abs(two[::50][:len(P)] - P).max() < 1e-4 and len(two) > 500
    assert np.abs(np.gradient(two, t, axis=0)[1:-1] - slope[1:-1]).max() < 1e-4
    bonds = [one_bond(7, b) for b in range(3)]
    step = [evolved(7, 4, bonds, at_once(0.02), dt=dt).sum(1) for dt in (0.025, 0.0125, 0.00625)]
    assert np.abs(step[1] - step[2]).max() < 1e-3 and np.abs(step[1] - step[2]).max() < np.abs(step[0] - step[1]).max()
    for k in (4, 2, 1, 3):
        for name, light in (("at once", at_once), ("slowly ", slowly)):
            got = {g: evolved(7, k, bonds, light(g)) for g in (0.02, 0.01, 0.005)}
            print(f"   ψ_{k}, light {name}: " + ";  ".join(f"γ = {g}: {np.round(v.sum(1), 3) + 0.0}" for g, v in got.items()))
            if light is slowly:
                goal = np.array([limit(7, k, V, slow_course()) for V in bonds])
                off = [np.abs(v - goal).max() for v in got.values()]
                print(f"      limit {np.round(goal.sum(1), 3) + 0.0}; the largest distance from it at any place: " + ", ".join(f"{x:.4f}" for x in off))
                assert off[1] < 0.6 * off[0] and off[2] < 0.6 * off[1] and off[2] < 5e-3
            elif k in (2, 4):
                assert min(np.abs(v.sum(1)).max() for v in got.values()) > 0.3


def beats(N, k):
    """The beats that ψ_k gets from weak light: frequency, its pairs of waves (a, b), their shapes, how hard each is driven."""
    psi, E = waves(N)
    found = {}
    for a in range(N):
        for b in range(a + 1, N):
            found.setdefault(round(E[a] - E[b], 9), []).append((a, b))
    for pitch, pairs in found.items():
        shapes = np.array([psi[:, a] * psi[:, b] for a, b in pairs])
        drive = shapes @ psi[:, k - 1] ** 2
        if np.abs(drive).max() > 1e-12:
            yield pitch, pairs, shapes, drive


def with_tempo(N, k, V):
    """f_j in weak light that is there at once and steady: the slow fall and the tempos, each with its share in ∫w²."""
    psi = waves(N)[0]
    h, r, s = psi[:, k - 1] ** 2, N / (N + 1), STEADY[1][:, None]
    n = 1 / N + (h - 1 / N) * np.exp(-r * s)
    own = ((s * ((1 - n) * r * (n - 1 / N) - h * np.exp(-s) / 2)) ** 2).sum(0)
    total, answer = own.copy(), own * limit(N, k, V)
    for pitch, pairs, shapes, drive in beats(N, k):
        fade, R = np.linalg.eigh(np.eye(len(pairs)) - shapes @ shapes.T)                    # the light mixes equal pitches
        size = (np.exp(-fade * s) * (R.T @ drive)) @ R.T
        tempo = [(psi[:, a] @ V @ psi[:, a] - psi[:, b] @ V @ psi[:, b]) / pitch for a, b in pairs]
        assert np.ptp(tempo) < 1e-12                                                        # one tempo for one pitch
        share = ((s * (1 - n) * 2 * (size @ shapes)) ** 2).sum(0) / 2
        total, answer = total + share, answer + share * tempo[0]
    return answer / total, 1 - own / total


def check_tempo():
    print("4. Light that is there at once: the slow fall and the tempo of each beat, N = 7, Σ_j f_j at the three bonds")
    bonds = [one_bond(7, b) for b in range(3)]
    for k in (2, 4, 1):
        made, share = zip(*(with_tempo(7, k, V) for V in bonds))
        seen = evolved(7, k, bonds, at_once(0.002))
        off = np.abs(np.array(made) - seen).max()
        print(f"   ψ_{k}: {np.round(np.sum(made, 1), 3)}; evolved at γ = 0.002 {np.round(seen.sum(1), 3)}, largest distance at any place {off:.3f}; "
              f"the beats' share by place {np.round(share[0], 2)}")
        assert off < 3e-3 if k in (2, 4) else off > 0.5        # ψ_1 has its swing, the entry with ψ_3, besides
    for N, k in ((7, 2), (7, 4), (5, 3)):
        left = [((1 - with_tempo(N, k, one_bond(N, b))[1]) * limit(N, k, one_bond(N, b))).sum() for b in range(N // 2)]
        print(f"   N = {N}, ψ_{k}: of each sum the slow fall leaves {np.round(left, 3) + 0.0}")
        assert np.abs(left).max() < 1e-10 if N == 7 else np.abs(left).max() > 0.2
    for N in range(2, 61):
        psi, E = waves(N)
        for k in range(1, N + 1):
            if spacing(N, k) in (2, 3, 4):
                pitches = np.array([b[0] for b in beats(N, k)] or [99])
                met = [m + 1 for m in range(N) if m != k - 1 and np.abs(abs(E[k - 1] - E[m]) - pitches).min() < 1e-9
                       and max(abs(psi[:, k - 1] @ one_bond(N, b) @ psi[:, m]) for b in range(N - 1)) > 1e-12]
                extra = spacing(N, k) == 4 and (N + 1) % 12 == 0
                assert met == ([(N + 1) // 2] if extra else []), (N, k, met)
                diagonal = 2 * psi[:-1] * psi[1:]              # V_mm, one row for each bond
                apart = [np.ptp([diagonal[:, a] - diagonal[:, b] for a, b in pairs], axis=0).max() for _, pairs, _, _ in beats(N, k)]
                assert max(apart, default=0) > 1e-3 if extra else max(apart, default=0) < 1e-12    # one frequency, one tempo
    print("   N = 2 to 60: an entry of V that swings with a beat, or two tempos for one frequency, only for d = 4 and N + 1 a multiple of 12")


def check_needs():
    print("5. What it needs")
    rng = np.random.default_rng(0)
    t = np.linspace(0, 3, 3001)
    courses = STEADY, (t, t ** 2, 2 * t), (t, t - 0.9 * np.sin(5 * t) / 5, 1 - 0.9 * np.cos(5 * t)), slow_course(0.5), slow_course(10)
    for N, k in ((7, 4), (8, 3), (11, 4), (7, 2), (11, 3)):
        V = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
        V = V + V.conj().T
        sides, psi = np.add.outer(range(N), range(N)) % 2, waves(N)[0]
        pair = np.outer(psi[:, k - 1], psi[:, N - k])
        pair = pair + pair.T
        odd_even, free = V * sides, V - pair * (pair * V).sum().real / (pair ** 2).sum()    # the real entry with the partner taken out
        node = np.diag((np.arange(1, N + 1) * k % (N + 1) == 0).astype(float))
        size = [np.abs(limit(N, k, M).sum()) for M in (odd_even, free, node, V)]
        print(f"   N = {N}, ψ_{k}, d = {spacing(N, k)}: hopping between odd and even {size[0]:.0e}, no real entry with the partner {size[1]:.0e}, "
              f"energy on the nodes {size[2]:.0e}, any change {size[3]:.0e}")
        assert max(size[:3]) < 1e-9 and (size[3] < 1e-9 if spacing(N, k) < 4 else size[3] > 0.1)
        for course in courses:
            assert max(np.abs(limit(N, k, one_bond(N, b), course).sum()) for b in range(N - 1)) < 1e-10
    print(f"   N = 7, ψ_2, an energy at place 2: {limit(7, 2, np.diag(np.eye(7)[1])).sum():.2f}")
    for N, k, glass in ((7, 2, [1, 1, 1, 3, 1, 1, 1]), (7, 4, [1, 0, 1, 2, 1, 4, 1]), (8, 3, [1, 1, 3, 1, 1, 0, 1, 1]), (7, 4, [2, 1, 1, 1, 1, 1, 1]), (7, 2, [2, 1, 1, 1, 1, 1, 1])):
        size = [np.abs(evolved(N, k, [one_bond(N, b) for b in range(N - 1)], slowly(g), glass=glass).sum(1)).max() for g in (0.01, 0.005)]
        print(f"   N = {N}, ψ_{k}, light {glass}, slowly: largest |Σ_j f_j| over the bonds {size[0]:.4f} at γ = 0.01, {size[1]:.4f} at 0.005")
        assert size[1] < 0.5 * size[0] if glass[0] == 1 else min(size) > 0.3    # goes to zero with γ, or does not
    bonds = [one_bond(7, b) for b in range(6)]
    for k in (2, 4):                                          # light that does not come up from zero
        size = [np.abs(evolved(7, k, bonds, lambda t: g / 2 + slowly(g)(t) / 2).sum(1)).max() for g in (0.01, 0.005)]
        print(f"   N = 7, ψ_{k}, light from γ/2 slowly to γ: largest |Σ_j f_j| over the bonds {size[0]:.3f} at γ = 0.01, {size[1]:.3f} at 0.005")
        assert min(size) > 0.2


if __name__ == "__main__":
    check_rates()
    check_limit()
    check_evolved()
    check_tempo()
    check_needs()
