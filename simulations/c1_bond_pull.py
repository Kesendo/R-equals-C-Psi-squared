#!/usr/bin/env python3
"""c1_bond_pull.py: which bond answers most (experiments/dynamics/WHICH_BOND_ANSWERS_MOST.md).

c_1(b) is the slope at δJ = 0 of Σ_i ln α_i for a change of bond b, start (|vac⟩ + |ψ_1⟩)/√2,
uniform XY chain. The slope at seat i is ⟨w_i, δP_i⟩/⟨w_i, w_i⟩ over the sampled times, with
w_i = t·dP_i/dt the seat's own motion and δP_i the first-order change of its purity. Read here:

  1. the arrival: N times the first-order change of the density ψ_1(i)² of the lowest sine
     mode when a bond and its mirror image change by half each;
  2. the factor between a seat's answer and its arrival, split exactly into what the slow
     part of the own motion and what its beats give to it;
  3. how far each seat's purity falls by itself, 1/N - ψ²/2 + ψ⁴/2 - 1/(2N²);
  4. c_1(b) as a common part plus a rest, the rest beside what leaves the middle and beside
     three other candidates, at eight settings of light and window.

Prints only; under a minute.
"""
import numpy as np
from scipy.linalg import expm_frechet

import eq021_c1_parts as parts

SETTINGS = [(0.05, 20), (0.01, 100), (0.002, 500), (0.05, 10), (0.05, 40), (0.1, 20), (0.01, 20), (0.5, 20)]
np.set_printoptions(linewidth=170, suppress=True)


def pair(N, b):
    return (parts.bond(N, b) + parts.bond(N, N - 2 - b)) / 2


def arrival(N, V):
    """N times the first-order change of ψ_1(i)² for the hopping h + δ·V."""
    M, E = parts.modes(N), 2 * np.cos(np.pi * np.arange(1, N + 1) / (N + 1))
    q = M[0]
    return 2 * N * q * sum(M[m] * (M[m] @ V @ q) / (E[0] - E[m]) for m in range(1, N))


def arrival_by_step(N, V, d):
    up, down = (np.linalg.eigh(parts.hopping(N) + s * d * V)[1][:, -1] ** 2 for s in (1, -1))
    return N * (up - down) / (2 * d)


def own_motion(N, t):
    """t·dP/dt at every seat, split into (the slow part, the beats of the populations)."""
    q = parts.modes(N)[0]
    w, R = np.linalg.eig(parts.blocks(parts.hopping(N))[0])
    A = R[np.arange(N) * (N + 1)] * np.linalg.solve(R, np.outer(q, q).reshape(-1).astype(complex))
    E, still = np.exp(np.outer(t, w)), np.abs(w.imag) < 1e-6
    n, dn = (E @ A.T).real, ((E * w) @ A.T).real
    ns, dns = (E[:, still] @ A[:, still].T).real, ((E * w)[:, still] @ A[:, still].T).real
    fade = 2 * parts.GAMMA * q ** 2 * np.exp(-4 * parts.GAMMA * t)[:, None]
    slow = t[:, None] * ((ns - 1) * dns - fade)
    return slow, t[:, None] * ((n - 1) * dn - fade) - slow


def change(N, dL, dF):
    """First-order change of every seat's purity along the window, for a change of the two generators."""
    q = parts.modes(N)[0]
    L, F = parts.blocks(parts.hopping(N))
    U, dU = expm_frechet(L * parts.STEP, dL * parts.STEP)
    G, dG = expm_frechet(F * parts.STEP, dF * parts.STEP)
    x, f = np.outer(q, q).reshape(-1).astype(complex), q.astype(complex)
    y, g, seats, out = 0 * x, 0 * f, np.arange(N) * (N + 1), []
    for _ in range(parts.POINTS):
        out.append((x[seats].real - 1) * y[seats].real + (f.conj() * g).real)
        x, y, f, g = U @ x, U @ y + dU @ x, G @ f, G @ g + dG @ f
    return np.array(out)


def by_bond(N, V):
    return change(N, parts.lift(V), -1j * V)


def by_light(N):
    """For a common relative change of the light."""
    return change(N, np.diag([0.0 if a == c else -4 * parts.GAMMA for a in range(N) for c in range(N)]),
                  -2 * parts.GAMMA * np.eye(N))


def middle(N):
    return [N // 2] if N % 2 else [N // 2 - 1, N // 2]


def alike(weight, a, b):
    """Cosine of two bond profiles, each bond counted once, the mean of b taken off."""
    b = b - (weight * b).sum() / weight.sum()
    return (weight * a * b).sum() / np.sqrt((weight * a * a).sum() * (weight * b * b).sum())


def norm(a):
    return np.sqrt((a ** 2).sum(0))


def setting(gamma, window):
    parts.GAMMA = gamma
    parts.POINTS = max(51, int(round(window / 0.4)) + 1)
    parts.STEP = window / (parts.POINTS - 1)
    parts.TIMES = np.arange(parts.POINTS) * parts.STEP


def check_exact():
    print("Own fall of the purity, seat 0 to the middle, times N; and how much of its drop it climbs back")
    setting(0.05, 20)
    for N in range(4, 13):
        moved = np.array([arrival(N, pair(N, b)) for b in range(N // 2)])
        count = np.array([1 if 2 * b == N - 2 else 2 for b in range(N // 2)])
        assert np.abs(count @ moved).max() < 1e-12                    # a common change leaves ψ_1 as it is
        off = [np.abs(arrival_by_step(N, pair(N, 0), d) - moved[0]).max() for d in (2e-2, 1e-2)]
        assert abs(off[0] / off[1] - 4) < 0.05                        # the finite step's error falls as d²
        slow, beat = own_motion(N, parts.TIMES)
        w = slow + beat
        single, half = ((w * by_bond(N, V)).sum(0) / (w ** 2).sum(0) for V in (parts.bond(N, 0), pair(N, 0)))
        assert np.abs(single - sum(parts.slope(N, parts.bond(N, 0)))).max() < 1e-9       # two routes
        odd = single - half
        assert abs(odd.sum()) < 1e-10 and np.abs(odd).max() > 0.2     # the bond's odd half drops out
        common, light = ((w * D).sum(0) / (w ** 2).sum(0) for D in (by_bond(N, parts.hopping(N)), by_light(N)))
        assert np.abs(common + light - 1).max() < 1e-9                # scaling both is scaling time
        q2 = parts.modes(N)[0] ** 2
        n = sum(parts.populations(N, times=np.array([0.0, 4000.0])))
        P = 1 - n + n ** 2 / 2 + np.array([q2, 0 * q2]) / 2
        fall = 1 / N - q2 / 2 + q2 ** 2 / 2 - 1 / (2 * N ** 2)
        assert np.abs(P[0] - P[1] - fall).max() < 1e-10
        t = np.linspace(0, parts.TIMES[-1], 4001)
        n = sum(parts.populations(N, times=t))
        step = np.diff(1 - n + n ** 2 / 2 + q2 * np.exp(-4 * parts.GAMMA * t)[:, None] / 2, axis=0)
        climb = step.clip(min=0).sum(0) / -step.clip(max=0).sum(0)
        h = (N + 1) // 2
        assert climb[:h - 1].max() < climb[h - 1]                     # the middle climbs back most
        print(f"{N:>2} fall {np.round(N * fall[:h], 3)}  climb {np.round(climb[:h], 2)}"
              f"  to all bonds together {np.round(common[:h], 2)}")
    for N in (41, 401):
        q2 = 2 / (N + 1)
        print(f"{N:>3} middle: N² times the fall {N * N * (1 / N - q2 / 2 + q2 ** 2 / 2 - 1 / (2 * N * N)):.3f} (5/2 in the limit)")
    for gamma in (0.05, 0.5):
        setting(gamma, 20)
        n = sum(parts.populations(7, times=np.array([0.0, 1 / (2 * gamma)])))[:, 3]
        print(f"γ₀ = {gamma}: when |φ|² has faded to 0.14, the middle of 7 seats still holds "
              f"{(n[1] - 1 / 7) / (n[0] - 1 / 7):.2f} of its excess population")


def read(N, gamma, window):
    pairs = [pair(N, b) for b in range(N // 2)]
    moved = np.array([arrival(N, V) for V in pairs])
    dP = np.array([by_bond(N, V) for V in pairs])
    slow, beat = own_motion(N, parts.TIMES)
    w = slow + beat
    seats = (dP * w).sum(1) / (w ** 2).sum(0)
    count = np.array([1 if 2 * b == N - 2 else 2 for b in range(N // 2)])
    c1 = seats.sum(1)
    common = (count * c1).sum() / (N - 1)
    rest, half, x, q = c1 - common, (N + 1) // 2, np.arange(N) - (N - 1) / 2, parts.modes(N)[0]
    size = (moved ** 2).sum(0)
    size = np.where(size > 1e-20, size, np.nan)
    answer = (moved[:, None] * dP).sum(0) / size                    # change of the curve per arrival
    factor = (answer * w).sum(0) / (w ** 2).sum(0)
    of_slow, of_beats = ((answer * part).sum(0) / (w ** 2).sum(0) for part in (slow, beat))
    without = (answer * slow).sum(0) / (slow ** 2).sum(0)
    pull = -moved[:, middle(N)].sum(1)
    others = [moved @ x ** 2, -np.arange(N // 2, dtype=float), -q[:N // 2] * q[1:N // 2 + 1]]
    cos = [alike(count, rest, p) for p in [pull] + others]
    scale = (count * rest * pull).sum() / (count * pull ** 2).sum()
    lead = int(np.abs(c1).argmax())
    lead_rest = "tie" if N == 5 else int(np.abs(rest).argmax())     # N = 5: two pairs, sum zero
    print(f"{N:>2} c_1 {np.round(c1, 2)}  common {common:.3f}  rest {np.round(rest, 2)}")
    print(f"   leaves the middle {np.round(pull, 2)}, times the size {np.round(scale * pull, 2)}")
    print(f"   leads: {lead}, in the rest: {lead_rest};  alike: middle {cos[0]:.3f}, "
          f"spread {cos[1]:.3f}, ramp {cos[2]:.3f}, bond density {cos[3]:.3f};  size {scale:.2f}")
    print(f"   by seat: factor {np.round(factor[:half], 2)} = from the slow part {np.round(of_slow[:half], 2)}"
          f" + from the beats {np.round(of_beats[:half], 2)}")
    follows = (moved * seats).sum(0) / np.sqrt(size * (seats ** 2).sum(0))
    print(f"            follows its arrival over the bonds, cosine {np.round(follows[:half], 2)}")
    print(f"            beats/slow {np.round((norm(beat) / norm(slow))[:half], 2)}  factor without beats {np.round(without[:half], 2)}")
    if N >= 6:
        assert cos[0] > max(cos[1:])
    if N >= 6 and gamma < 0.5:
        assert lead_rest == N // 2 - 1
        assert factor[half - 1] < factor[:half - 2].min()           # the seat beside the middle is not compared
    if N >= 6 and gamma * window == 1:
        assert norm(beat)[half - 1] > norm(slow)[half - 1] and without[half - 1] > without[0]
        assert of_beats[half - 1] < 0 < of_beats[0]                 # against the change, and with it
    if N >= 6 and gamma == 0.5:
        assert cos[0] < 0.9


def main():
    check_exact()
    for gamma, window in SETTINGS:
        setting(gamma, window)
        print(f"\nγ₀ = {gamma}, window 0 to {window}")
        for N in range(4, 13):
            read(N, gamma, window)


if __name__ == "__main__":
    main()
